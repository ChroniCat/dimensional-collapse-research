"""Read the axis stability records and verify their analytic values."""
import argparse
from itertools import product
from math import sqrt
from pathlib import Path
from validation.audit import require
from validation.audit_round3 import read, index, close


def audit(folder):
    folder=Path(folder)
    rows=read(folder,'axis_stability_vector',24,'j n eigen physical at_half')
    grid=index(rows,'j n',product(range(6),range(4)))
    for (j,n),row in grid.items():
        close(row['eigen'],(1+j+sqrt(1+j*j)+2*n)**2-6,'vector eigenvalue')
        require(row['physical']==int(j!=0 or n!=0),'reconstruction exception')
    close(min(r['eigen'] for r in rows if r['physical']),4*sqrt(2),'vector physical gap')
    values=read(folder,'axis_stability_vacuum',9,'j matter radius')
    index(values,'j',[(j,) for j in range(9)])
    for r in values:
        close(r['matter'],r['j']**2-1,'BF channel')
        close(r['radius'],r['j']**2+4,'radion channel')
    cert=read(folder,'axis_stability_certificate',12,'j minor degree zeros min_positive midpoint')
    table=index(cert,'j minor',product(range(3),range(1,5)))
    halves={0:(3,9,12,45),1:(4,16,40,68),2:(7,49,280,1538)}
    for (j,m),r in table.items():
        require(r['degree']==(2,4,7,12)[int(m)-1] and
                0<=r['zeros']<r['degree']+1 and r['min_positive']>0,'Bernstein schema')
        close(r['midpoint'],halves[j][int(m)-1],'exact determinant at midpoint')
    print('Axis stability records passed for 24 vector modes, 9 vacuum modes and 12 exact certificates')


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('folder',type=Path,default=Path('results'),nargs='?')
    audit(cli.parse_args().folder)
