"""Independent coordinate/denominator checks. No FIMO executable required."""
import itertools
import math
import random
import tempfile
import unittest
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from p1bs_context.common import revcomp,write_tsv,read_tsv,save_json
from p1bs_context.context import (REGIONS,FILTERS,extended_window,relative_interval,absolute_interval,
    partition,subtract,intersect,valid_start_intervals,acgt_runs,length,denominators,site_context,gene_counts)
from p1bs_context.motifs import exact_sites,consensus_pwm,symmetric_background
from p1bs_context.sequence import merge_intervals,parse_gff
from p1bs_context.pipeline import _union_windows,_map_exact,fimo_rows,check_contract


def gene(strand='+'):
    return dict(gene='Cre01.g1',chrom='chr1',gene_start0=6000,gene_end0=8000,
                gene_strand=strand,primary_transcript='tx1')


class Coordinates(unittest.TestCase):
    def test_extended_downstream_uses_three_prime_not_five_prime(self):
        plus=extended_window(gene(),20000)
        minus=extended_window(gene('-'),20000)
        self.assertEqual((plus['window_start0'],plus['window_end0']),(1000,11000))
        self.assertEqual((minus['window_start0'],minus['window_end0']),(3000,13000))
        for m in (plus,minus):
            for a,b in ((-5000,-4992),(-8,0),(0,8),(2000,2008),(4992,5000)):
                self.assertEqual(relative_interval(m,*absolute_interval(m,a,b)),(a,b))
        self.assertEqual(relative_interval(minus,3000,3008,'gene3prime_boundary0'),(2992,3000))

    def test_chromosome_clipping_does_not_move_anchor(self):
        g=gene(); g.update(gene_start0=100,gene_end0=200)
        m=extended_window(g,1000)
        self.assertEqual((m['window_start0'],m['window_end0']),(0,1000))
        self.assertEqual(relative_interval(m,0,8),(-100,-92))
        self.assertTrue(m['chromosome_clipped'])

    def test_plus_minus_structural_categories_and_intron_number(self):
        fs=[(6000,6500,'exon'),(7000,8000,'exon'),(6000,6100,'five_prime_UTR'),
            (6100,6500,'CDS'),(6500,7000,'intron'),(7000,7800,'CDS'),(7800,8000,'three_prime_UTR')]
        for strand in ('+','-'):
            m=extended_window(gene(strand),20000)
            ctx=dict(gene=m['gene'],segments=partition(m,fs),features=fs,neighbors=[],all_cds=[(6100,6500),(7000,7800)])
            h=site_context(m,6800,6808,'GGATATAC',ctx)
            self.assertEqual(h['region'],'intron'); self.assertEqual(h['intron_numbers'],'1')
            self.assertEqual(h['word_gene_orientation'],'GGATATAC' if strand=='+' else revcomp('GGATATAC'))
            crossing=site_context(m,6496,6504,'GGATATAC',ctx)
            self.assertEqual(crossing['region'],'boundary_spanning')
            self.assertTrue(crossing['own_primary_CDS_overlap'])

    def test_overlapping_gene_windows_scan_once_and_map_twice(self):
        m1=extended_window(gene(),20000)
        g2=gene('-'); g2.update(gene='Cre01.g2',gene_start0=9000,gene_end0=10000)
        m2=extended_window(g2,20000)
        self.assertEqual(_union_windows([m1,m2]),{'chr1':[(1000,15000)]})
        metas={m['gene']:dict(m,label=m['gene'],module='MO',main_scope=True) for m in (m1,m2)}
        ctx={g:dict(gene=g,segments=partition(m,[]),features=[],all_cds=[],neighbors=[]) for g,m in metas.items()}
        loci=[dict(locus_id='x',chrom='chr1',genomic_start0=7000,genomic_end0=7008,word_genomic_forward='GGATATAC')]
        mapped=_map_exact(loci,metas,ctx)
        self.assertEqual(len(mapped),2)
        self.assertEqual(len({h['locus_id'] for h in mapped}),1)


class Denominators(unittest.TestCase):
    def test_interval_operations_against_independent_integer_sets(self):
        rng=random.Random(37)
        for _ in range(100):
            x=[sorted(rng.sample(range(60),2)) for _ in range(7)]
            y=[sorted(rng.sample(range(60),2)) for _ in range(5)]
            sx={i for a,b in x for i in range(a,b)}
            sy={i for a,b in y for i in range(a,b)}
            self.assertEqual({i for a,b in subtract(x,y) for i in range(a,b)},sx-sy)
            self.assertEqual({i for a,b in intersect(x,y) for i in range(a,b)},sx&sy)

    def test_N_and_disconnected_introns_do_not_create_scan_windows(self):
        self.assertEqual(length(valid_start_intervals(acgt_runs('AAAAAAA'+'N'+'CCCCCCC'))),0)
        self.assertEqual(valid_start_intervals([(0,8),(20,28)]),[(0,1),(20,21)])

    def test_partition_denominators_against_bruteforce_with_neighbor_filters(self):
        m=dict(gene(),window_start0=5980,window_end0=6040,gene5prime_boundary0=6000,gene3prime_boundary0=8000)
        seq='ACGT'*15
        seq=seq[:12]+'N'+seq[13:]
        ctx=dict(gene=m['gene'],segments=[(5980,6000,'upstream_0_1kb'),(6000,6010,'five_prime_UTR'),(6010,6040,'CDS')],
                 features=[],neighbors=[(5986,5990,'neighbor')],all_cds=[(6010,6040)])
        for rule in FILTERS:
            starts,bases=denominators(m,seq,ctx,rule)
            expected={r:set() for r in (*REGIONS,'full_context')}
            for a in range(5980,6040-7):
                b=a+8
                word=seq[a-5980:b-5980]
                if 'N' in word: continue
                if rule!='all_contexts' and a<5990 and b>5986: continue
                if rule=='no_CDS_no_neighbor_overlap' and a<6040 and b>6010: continue
                region=next((r for x,y,r in ctx['segments'] if x<=a and b<=y),'boundary_spanning')
                expected[region].add(a); expected['full_context'].add(a)
            for region in expected:
                self.assertEqual({i for a,b in starts[region] for i in range(a,b)},expected[region])

    def test_missing_gene_and_empty_region_are_not_negative_results(self):
        reg=[dict(gene='missing',label='CrMissing',main_scope=False,sequence_status='annotation_missing')]
        rows,aggregate=gene_counts(reg,{}, {},{},[])
        self.assertTrue(all(r['exact_loci']=='NA' for r in rows))
        self.assertTrue(all(r['percent_genes_with_site']=='NA' for r in aggregate))


class MotifAndInput(unittest.TestCase):
    def test_all_16_exact_words_and_reverse_complements(self):
        for x,y in itertools.product('ACGT',repeat=2):
            word='G'+x+'ATAT'+y+'C'
            for s in (word,revcomp(word)):
                hits=list(exact_sites(s))
                self.assertEqual(len(hits),1)
                self.assertEqual((hits[0]['start1'],hits[0]['stop1']),(1,8))
        self.assertEqual(list(exact_sites('GNATATNC')),[])

    def test_synthetic_N_positions_are_score_neutral_under_GC_background(self):
        bg=symmetric_background(dict(A=10,T=10,C=90,G=90))
        pwm=consensus_pwm('GNATATNC',bg)
        for pos in (1,6):
            for i,b in enumerate('ACGT'):
                self.assertAlmostEqual(math.log2(pwm[pos][i]/bg[b]),0)
        for i,row in enumerate(pwm):
            self.assertAlmostEqual(sum(row),1)
            for j in range(4): self.assertAlmostEqual(row[j],pwm[7-i][3-j])

    def test_gff_primary_transcript_and_intron_not_alternative_isoform(self):
        with tempfile.TemporaryDirectory() as t:
            p=Path(t)/'x.gff3'
            p.write_text('chr1\tx\tgene\t1\t100\t.\t-\t.\tID=Cre01.g1\n'
                'chr1\tx\tmRNA\t1\t100\t.\t-\t.\tID=tx1;Parent=Cre01.g1;longest=1\n'
                'chr1\tx\texon\t1\t20\t.\t-\t.\tParent=tx1\n'
                'chr1\tx\texon\t41\t100\t.\t-\t.\tParent=tx1\n'
                'chr1\tx\tmRNA\t1\t100\t.\t-\t.\tID=tx2;Parent=Cre01.g1\n'
                'chr1\tx\texon\t1\t100\t.\t-\t.\tParent=tx2\n')
            genes,_,_,features=parse_gff(p)
            self.assertEqual(genes['Cre01.g1']['primary_transcript'],'tx1')
            self.assertIn((20,40,'intron'),features['Cre01.g1'])

    def test_empty_fimo_tsv_keeps_schema_and_missing_q_fails(self):
        with tempfile.TemporaryDirectory() as t:
            p=Path(t)/'fimo.tsv'
            fields=['motif_id','sequence_name','start','stop','strand','score','p-value','q-value','matched_sequence']
            write_tsv(p,[],fields)
            self.assertEqual(fimo_rows(p),[])
            write_tsv(p,[],[f for f in fields if f!='q-value'])
            with self.assertRaises(ValueError): fimo_rows(p)

    def test_changed_configuration_and_changed_reference_reject_resume(self):
        with tempfile.TemporaryDirectory() as t:
            root=Path(t); p=root/'input'; p.write_text('A')
            c=dict(genome=str(p),gff=str(p),prior=str(p),version='test')
            check_contract(root/'out',c)
            with self.assertRaises(ValueError): check_contract(root/'out',dict(c,version='changed'))
            p.write_text('AA')
            with self.assertRaises(ValueError): check_contract(root/'out',c)

if __name__=='__main__': unittest.main()
