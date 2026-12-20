"""Test the ambiguity in 'free' while retaining the stated residual and lever."""
from limits import config,work
from audits import example
import csv
if __name__=='__main__':
    with open('limits.csv') as f:
        fields=next(csv.reader(f))
    with open('quoted_eccentric.csv','w') as out:
        w=csv.writer(out)
        w.writerow(fields)
        for j,(ein,i,o) in enumerate([(.5,None,None),(.95,None,None),(.999,None,None),(.999,25,60)]):
            row=work(('quoted',ein,i,o,768,103501+j))
            w.writerow(row)
            print('e limit, i, node, chi0, chi1, delta, starts, hits, limit',*row[1:10])
            example(dict(zip(fields,row)))
