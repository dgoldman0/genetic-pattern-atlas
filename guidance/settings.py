"""Study roster, fixed input bindings and portable tables."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(1,str(HERE.parent/'structures'))
from protocol import (BUDGET, CAL, TEST, N, WIDTH, SIZE, check_source, checked, digest,
                      load, save, table, read, require)

MODES = ('phased','sparse')
MAIN = ('positive','negative','axis','exception')
NULL = ('balanced','random')
EXTRA = ('extra','sham')
WORLDS = MAIN + NULL + EXTRA
ARMS = ('fixed_blind','fixed_sites','blind','x','y','sites','x_sequence',
        'y_sequence','branch','pieces','claim','decoy','revise')
ADDITIONAL = ('extend_x','extend_branch','follow_y')
CONTROLS = ('positive','sham')
ALL = ARMS + ADDITIONAL
EVIDENCE = HERE/'evidence'


def roster(world):
    core = ARMS if world in MAIN+NULL else ('y',)
    return core + (ADDITIONAL if world in ('positive',)+EXTRA else ())


def bind():
    check_source()
    for r in read(HERE/'dependencies.tsv'):
        checked((HERE.parent/r['file']).read_bytes(),r)


def export(tables,out):
    if out is not None:
        out.mkdir(parents=True,exist_ok=False)
    for name,rows in tables.items():
        path = (out or EVIDENCE)/(name+'.tsv')
        if out:
            path.write_bytes(table(rows))
        else:
            require(table(rows)==path.read_bytes(),'Changed summary '+name)
