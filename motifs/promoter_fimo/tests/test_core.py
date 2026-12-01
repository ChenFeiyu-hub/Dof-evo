import math
import tempfile
import unittest
from collections import Counter
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from promoter_fimo.common import fasta, revcomp, write_fasta
from promoter_fimo.motifs import (exact_sites, consensus_pwm, symmetric_background,
                                 attainable_diagnostics, read_meme_inventory, write_meme)
from promoter_fimo.sequence import IntervalIndex, extract_window, genomic_site, parse_gff, feature_context
from promoter_fimo.pipeline import fimo_rows, check_contract


class CoreTests(unittest.TestCase):
    def test_WAAAG_five_base_rule_and_both_strands(self):
        for seq in ("AAAAG", "TAAAG", "CTTTT", "CTTTA"):
            self.assertEqual(len(list(exact_sites(seq))), 1)
        for seq in ("AAAG", "CTTT", "ANAAG", "WAAAG"):
            self.assertEqual(len(list(exact_sites(seq))), 0)

    def test_P1BS_palindrome_overlap_and_ambiguity(self):
        self.assertEqual(revcomp("GCATATGC"), "GCATATGC")
        hits = list(exact_sites("GCATATGCATATGC"))
        self.assertEqual([(h["start1"], h["stop1"], h["strand_relative_to_gene"]) for h in hits], [(1,8,"both"),(7,14,"both")])
        self.assertFalse(list(exact_sites("GNATATGC")))

    def test_plus_minus_windows_and_coordinate_roundtrip(self):
        genome = {"chr1":"ACGT"*2000}
        for strand in ("+", "-"):
            gene = dict(gene="G", chrom="chr1", gene_start0=2000, gene_end0=3500, gene_strand=strand)
            meta, seq = extract_window(gene, genome, 1500, 200)
            self.assertEqual(len(seq), 1700)
            self.assertEqual((meta["relative_start"],meta["relative_end"]),(-1500,200))
            for hs in ("+", "-"):
                co = genomic_site(meta, 1499, 1503, hs)
                word = genome['chr1'][co['genomic_start0']:co['genomic_end0']]
                oriented = seq[1498:1503] if hs == "+" else revcomp(seq[1498:1503])
                observed = word if co['motif_genomic_strand'] == "+" else revcomp(word)
                self.assertEqual(oriented, observed)
                self.assertEqual(co["region_zone"], "crosses_gene_5prime")
                self.assertEqual((co['relative_start'],co['relative_end']),(-2,3))

    def test_downstream_and_upstream_boundary_no_off_by_one(self):
        meta = dict(start0=500,end0=2200,gene_strand="+",relative_start=-1500)
        self.assertEqual(genomic_site(meta,1496,1500,"+")["region_zone"],"upstream")
        self.assertEqual(genomic_site(meta,1501,1505,"+")["region_zone"],"downstream")
        self.assertEqual(genomic_site(meta,1501,1505,"+")["relative_start"],0)

    def test_clipping_and_mask_coordinates(self):
        genome = {'x':'A'*3000}
        g=dict(gene='G',chrom='x',gene_start0=50,gene_end0=100,gene_strand='+')
        m,s=extract_window(g,genome,1500,200,IntervalIndex([(45,55)]))
        self.assertEqual((m['relative_start'],m['relative_end']),(-50,200))
        self.assertTrue(m['chromosome_clipped'])
        self.assertEqual(s[45:55],'N'*10)
        self.assertFalse(list(exact_sites('ANAAAG')))

    def test_interval_index_nested_boundaries(self):
        idx=IntervalIndex([(0,100,'a'),(10,11,'b'),(90,200,'c')])
        self.assertEqual([x[2] for x in idx.overlap(50,60)],['a'])
        self.assertEqual([x[2] for x in idx.overlap(100,101)],['c'])

    def test_gc_background_symmetric_and_N_score_neutral(self):
        bg=symmetric_background(Counter(A=10,T=20,C=60,G=80))
        self.assertEqual(bg['A'],bg['T']); self.assertEqual(bg['C'],bg['G'])
        matrix=consensus_pwm('GNATATNC',bg)
        for row in matrix:
            self.assertAlmostEqual(sum(row),1)
        for i in (1,6):
            for j,b in enumerate('ACGT'):
                self.assertAlmostEqual(math.log2(matrix[i][j]/bg[b]),0)

    def test_short_consensus_uniform_probability(self):
        rows=attainable_diagnostics(dict.fromkeys('ACGT',.25))
        self.assertAlmostEqual(rows[0]['exact_word_probability_one_strand'],1/512)
        self.assertAlmostEqual(rows[1]['exact_word_probability_one_strand'],1/4096)
        self.assertTrue(all(r['default_1e4_below_exact_word_probability'] for r in rows))

    def test_minimal_meme_inventory_and_duplicate_rejection(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/'x.meme';bg=dict.fromkeys('ACGT',.25)
            write_meme(p,[('WAAAG',consensus_pwm('WAAAG',bg),'synthetic')],bg)
            self.assertEqual(read_meme_inventory(p)[0]['width'],5)
            with p.open('a') as f:f.write('MOTIF WAAAG duplicate\nletter-probability matrix: w= 5\n')
            with self.assertRaises(ValueError):read_meme_inventory(p)

    def test_FIMO_empty_result_and_q_value_contract(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/'fimo.tsv'
            p.write_text('motif_id\tmotif_alt_id\tsequence_name\tstart\tstop\tstrand\tscore\tp-value\tq-value\tmatched_sequence\n# command\n')
            self.assertEqual(fimo_rows(p),[])
            p.write_text('motif_id\tp-value\n')
            with self.assertRaises(ValueError):fimo_rows(p)

    def test_reusing_output_with_different_range_fails(self):
        with tempfile.TemporaryDirectory() as td:
            check_contract(td,{'downstream':0})
            with self.assertRaises(ValueError):check_contract(td,{'downstream':200})

    def test_GFF_primary_feature_mapping(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/'x.gff3'
            p.write_text('chr\tx\tgene\t101\t900\t.\t-\t.\tID=Cre01.g000001_4532.v6.1\n'
              'chr\tx\tmRNA\t101\t900\t.\t-\t.\tID=t1;Parent=Cre01.g000001_4532.v6.1;longest=1\n'
              'chr\tx\tfive_prime_UTR\t801\t900\t.\t-\t.\tParent=t1\n'
              'chr\tx\tCDS\t501\t800\t.\t-\t.\tParent=t1\n')
            genes,cds,nb,features=parse_gff(p)
            g=genes['Cre01.g000001']
            self.assertEqual(g['gene_end0'],900)
            co={'genomic_start0':850,'genomic_end0':855}
            fc=feature_context(g,co,cds,nb,features)
            self.assertEqual(fc['primary_transcript_feature'],'five_prime_UTR')
            self.assertFalse(fc['any_annotated_CDS_overlap'])


if __name__=='__main__':unittest.main()
