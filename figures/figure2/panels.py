"""Frozen-table reader and categorical encodings for the main figure."""
from functools import lru_cache
import pandas as pd
import style as S

@lru_cache(None)
def read(path):return pd.read_csv(S.ROOT/path,sep='\t',low_memory=False)

KEYS=['B_0','G_WINDOW_early','G_WINDOW_late','I_WINDOW_early','I_WINDOW_late']
BC=['B_0','G_WINDOW_late','I_WINDOW_late']
SHORT={'B_0':'B','G_WINDOW_early':'GE','G_WINDOW_late':'GL','I_WINDOW_early':'IE','I_WINDOW_late':'IL'}
DC={'both_positive':S.POS,'both_negative':S.NEG,
    'dof_positive_psr1_negative':'#C4943C','dof_negative_psr1_positive':'#6F6DAD'}

def module_color(module,core=True):
    if module=='MO':return '#BCC5CC'
    if module=='Outside':return '#F0F2F3'
    color=S.COL.get(module,'#77828D')
    return color if core else S.pale(color)
