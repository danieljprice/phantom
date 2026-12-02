#!/usr/bin/env python3
"""
Write the table of reaction rate fits used in src/main/nuclear_network.f90
from a JINA REACLIB library file in the REACLIB 2 format, available from
https://reaclib.jinaweb.org or distributed with pynucastro (pynucastro/data)

Usage: reaclib2phantom.py reaclib_default2_20250330 > table.f90

then replace the table in nuclear_network.f90 with the output.

To add a reaction, add a line to the list of rates below and add the
reaction to the tables of reactions in nuclear_network.f90
"""
import sys

# number of reactants and products in each chapter of the library
NREAC = {1: (1, 1), 2: (1, 2), 3: (1, 3), 4: (2, 1), 5: (2, 2), 6: (2, 3), 7: (2, 4), 8: (3, 1), 9: (3, 2), 10: (4, 2), 11: (1, 4)}


def read(fn):
    lines = open(fn).read().split('\n')
    out = []
    i = 0
    while i + 3 < len(lines):
        ch = int(lines[i].strip())
        l1, l2, l3 = lines[i + 1:i + 4]
        nuc = [l1[5 + 5*k:10 + 5*k].strip() for k in range(6)]
        nuc = [n for n in nuc if n]
        label, rtype, rev = l1[43:47].strip(), l1[47], l1[48]
        q = float(l1[52:64])
        a = [float(l2[13*k:13*k + 13]) for k in range(4)] + [float(l3[13*k:13*k + 13]) for k in range(3)]
        nr, np_ = NREAC[ch]
        out.append(dict(ch=ch, reac=nuc[:nr], prod=nuc[nr:], label=label, rtype=rtype, rev=rev, q=q, a=a))
        i += 4
    return out


lib = read(sys.argv[1])
# name in code, reactants, products (a list of product channels are summed into one rate)
rates = [('pp',     ['p', 'p'],            [['d']],            'p(p,e+ nu)d'),
         ('he3he3', ['he3', 'he3'],        [['p', 'p', 'he4']], 'he3(he3,2p)he4'),
         ('he3he4', ['he4', 'he3'],        [['be7']],          'he3(he4,g)be7'),
         ('c12pg',  ['p', 'c12'],          [['n13']],          'c12(p,g)n13'),
         ('n14pg',  ['p', 'n14'],          [['o15']],          'n14(p,g)o15'),
         ('n15pg',  ['p', 'n15'],          [['o16']],          'n15(p,g)o16'),
         ('n15pa',  ['p', 'n15'],          [['he4', 'c12']],   'n15(p,a)c12'),
         ('o16pg',  ['p', 'o16'],          [['f17']],          'o16(p,g)f17'),
         ('3a',     ['he4', 'he4', 'he4'], [['c12']],          'he4(2a,g)c12'),
         ('c12ag',  ['he4', 'c12'],        [['o16']],          'c12(a,g)o16'),
         ('n14ag',  ['he4', 'n14'],        [['f18']],          'n14(a,g)f18'),
         ('o16ag',  ['he4', 'o16'],        [['ne20']],         'o16(a,g)ne20'),
         ('ne20ag', ['he4', 'ne20'],       [['mg24']],         'ne20(a,g)mg24'),
         ('c12c12', ['c12', 'c12'],        [['he4', 'ne20'], ['p', 'na23']], 'c12(c12,a)ne20 + c12(c12,p)na23')]
blocks, starts, n = [], [], 0
for name, reac, prods, desc in rates:
    sets = [e for e in lib if e['reac'] == reac and e['prod'] in prods and not (name == 'pp' and e['label'] != 'bet+')]
    assert len(sets) > 0, name
    assert all(e['rev'] == ' ' for e in sets), name
    starts.append(n + 1)
    labels = sorted(set(e['label'] for e in sets))
    blocks.append((desc, labels, sets))
    n += len(sets)
starts.append(n + 1)
print(f" integer, parameter :: nrates = {len(rates)}, nsets = {n}")
names = [f"i{r[0]} = {i+1}" for i, r in enumerate(rates)]
print(" integer, parameter :: " + ",".join(names[:7]) + ",&")
print("                       " + ",".join(names[7:]))
print(f" integer, parameter :: iset(nrates+1) = (/{','.join(str(s) for s in starts)}/)")
print(" real, parameter :: coeff(7,nsets) = reshape((/ &")
k = 0
for desc, labels, sets in blocks:
    print(f"    ! {desc} [{','.join(labels)}]")
    for e in sets:
        k += 1
        a = e['a']
        end = ' &' if k == n else ', &'
        print("    " + ", ".join(f"{x:.6e}" for x in a[:4]) + ", &")
        print("    " + ", ".join(f"{x:.6e}" for x in a[4:]) + end)
print("    /),shape(coeff))")
