#!/usr/bin/env python3
"""Recounts which parent the duplications of Claude Conjecture 152 came from, from the published tables. Python's standard library only.

usage: check152.py ICELAND.zip TURNER.xlsx HOTSPOTS.bed GENOME.fa
  ICELAND.zip   deCODE's release for Palsson 2025, https://doi.org/10.5281/zenodo.14025565
  TURNER.xlsx   Additional file 2 of Turner 2026, https://doi.org/10.1186/s40246-026-00961-8 (Tables S2 and S3)
  HOTSPOTS.bed  hotspots.bed, or any other list of intervals (GRCh38, zero-based)
  GENOME.fa     GRCh38 with chromosomes named chr1, chr2 and so on, and GENOME.fa.fai beside it

A site counts once. A duplication is an insertion of 3 or 4 bases that copies its neighbor, where the neighbor stands once.
Counts below five (Iceland, as on the conjecture's page) and below eleven (US families) are never printed, only limits.
A P value beside a limit is computed at the limit. Where any other small count would enter, no P value is printed."""
import bisect, collections, io, sys, zipfile
from fractions import Fraction as F
from math import comb, ceil, floor, log10
from sheets import rows

class Genome:
    def __init__(s, path):
        s.f = open(path, 'rb'); s.at = {}
        for l in open(path + '.fai'): n, size, off, per, width = l.split('\t'); s.at[n] = tuple(map(int, (size, off, per, width)))
    def get(s, c, a, b):                       # zero-based, half open, clipped to the chromosome
        size, off, per, width = s.at[c]; a, b = max(a, 0), min(b, size); x = off + a // per * width + a % per; y = off + b // per * width + b % per
        s.f.seek(x); return s.f.read(y - x).replace(b'\n', b'').decode().upper()

class Hotspots:
    def __init__(s, path):                     # header lines are skipped, overlapping intervals are merged
        s.m = collections.defaultdict(list); fields = [l.split() for l in open(path)]
        for c, a, b in sorted((v[0], int(v[1]), int(v[2])) for v in fields if len(v) > 2 and v[1].isdigit() and v[2].isdigit()):
            v = s.m[c]
            if v and a < v[-1][1]: v[-1] = (v[-1][0], max(b, v[-1][1]))
            else: v.append((a, b))
    def __contains__(s, site):                 # a site is (chromosome, one-based position of the base before the change)
        v = s.m.get(site[0], []); i = bisect.bisect_right(v, (site[1] - 1, float('inf'))) - 1; return i >= 0 and v[i][0] <= site[1] - 1 < v[i][1]

primitive = lambda w: not any(len(w) % k == 0 and w == w[:k] * (len(w) // k) for k in range(1, len(w)))
def kind(g, c, p, ref, alt):
    """The class of a change. For an insertion w, follow w's own rhythm outward on both sides and count how far the genome keeps to it."""
    if len(ref) == len(alt): return 'single base' if len(ref) == 1 else 'other'
    n = 0
    while n < min(len(ref), len(alt)) and ref[n] == alt[n]: n += 1
    ref, alt, p = ref[n:], alt[n:], p + n - 1  # p is now the last unchanged base
    if ref and alt: return 'other'
    if ref: return 'deletion of 3 or 4' if len(ref) in (3, 4) else 'other deletion'
    L = len(alt); reach = 12 * L + 40; left, right = g.get(c, p - reach, p), g.get(c, p, p + reach); a = b = 0
    while a < len(left) and left[-1 - a] == alt[(L - 1 - a) % L]: a += 1
    while b < len(right) and right[b] == alt[b % L]: b += 1
    if a + b < L: return 'insertion, not a copy'
    if a + b >= 2 * L or not primitive(alt): return 'copy inside a repeat'
    return 'duplication of 3 or 4' if L in (3, 4) else 'duplication of 5 or more' if L >= 5 else 'duplication of 1 or 2'

tail = lambda k, n: F(sum(comb(n, i) for i in range(k, n + 1)), 2 ** n)       # chance of k or more out of n when both parents are equally likely
def most(p, s=3):
    """p rounded UP to s significant digits, so that 'P <=' is true as printed"""
    k = s - 1 - floor(log10(float(p))); t = f'{float(F(ceil(F(p) * F(10) ** k)) / F(10) ** k):.{s}g}'; assert F(t) >= p; return t
def fisher(a, b, c, d):                                                       # one-sided: a of a+b against c of c+d
    n, r, k = a + b + c + d, a + b, a + c; s = t = comb(k, a) * comb(n - k, b)
    for x in range(a, min(r, k)): t = t * (k - x) * (r - x) // ((x + 1) * (n - k - r + x + 1)); s += t      # each term from the one before, exact
    return F(s, comb(n, r))
def tally(sites, inside):
    """sites: {(chromosome, position, alt): set of parents}. Returns (all, traced to the mother, traced to the father) on one side of the map."""
    v = [s for k, s in sites.items() if inside(k)]; both = sum(len(s) == 2 for s in v); return len(v), sum(s == {'m'} for s in v), sum(s == {'f'} for s in v), both

def main(iceland, turner, bed, genome):
    g, hot = Genome(genome), Hotspots(bed); auto = {f'chr{i}' for i in range(1, 23)}; inside = lambda k: k in hot; outside = lambda k: k not in hot
    for what, names in (('genome', g.at), ('hotspot list', hot.m)):
        if not auto & set(names): sys.exit(f'the {what} needs chromosomes named chr1, chr2 and so on')
    print('hotspots', sum(map(len, hot.m.values())), 'bases', sum(b - a for v in hot.m.values() for a, b in v))
    # Iceland
    z = zipfile.ZipFile(iceland); name = next(n for n in z.namelist() if n.endswith('dnms.tsv')); calls = []; P = {'mother': 'm', 'father': 'f'}
    for l in io.TextIOWrapper(z.open(name)):
        if l[0] == '#' or l.startswith('Chr\t'): continue
        c, p, ref, alt, child, parent, _ = l.rstrip('\n').split('\t')
        if c in auto: calls.append((c, int(p), ref, alt, child, P.get(parent, '')))
    n, t = collections.Counter(), collections.Counter()
    for c in calls: n[c[4]] += 1; t[c[4]] += bool(c[5])
    well = {k for k in n if t[k] > F(8, 10) * n[k]}
    print('Iceland: children', len(n), 'calls', len(calls), 'children over 80% traced', len(well))
    by = collections.defaultdict(lambda: collections.defaultdict(set)); byw = collections.defaultdict(lambda: collections.defaultdict(set)); kids = set()
    for c, p, ref, alt, child, parent in calls:
        k = kind(g, c, p, ref, alt); s = (c, p, ref + '>' + alt); by[k][s] |= set(parent)
        if child in well: byw[k][s] |= set(parent)
        if k == 'duplication of 3 or 4' and s in hot: kids.add(child)
    D = by['duplication of 3 or 4']; small = lambda x: 'at most 4' if x < 5 else x; ten = lambda x: 'at most 10' if x <= 10 else x
    N, M, Fa, both = tally(D, inside); No, Mo, Fo, botho = tally(D, outside); assert both == botho == 0; f = max(Fa, 4)   # the father's count used below: a count under five is taken as four
    print(f'  duplications of 3 or 4: {len(D)} sites; in hotspots {N}, from {len(kids)} children: mother {M}, father {small(Fa)}; elsewhere {No}: mother {Mo}, father {Fo}, traced {Mo + Fo}')
    print(f'    mother {M} and father at most {f} against an even split P <= {most(tail(M, M + f))}; against mother {Mo} and father {Fo} elsewhere P <= {most(fisher(M, f, Mo, Fo))}')
    n2, m2, f2, b2 = tally(byw['duplication of 3 or 4'], inside); a2 = tally(byw['duplication of 3 or 4'], outside)
    print(f'  children over 80% traced: {n2} in hotspots, mother {m2}; with all the others counted as fathers\', P <= {most(tail(m2, n2))}')
    print(f'    elsewhere in the same children: mother {a2[1]}, father {a2[2]}')
    more = lambda x, y, least: f'; more maternal inside, P <= {most(fisher(x[1], x[2], y[1], y[2]))}' if min(x[1], x[2]) >= least else ''   # never from a count shown as a limit
    print('  the same hotspots by class (mother, father), and elsewhere')
    for k in sorted(by):
        x, y = tally(by[k], inside), tally(by[k], outside)
        if x[1] + x[2]: print(f'    {k}: mother {small(x[1])}, father {small(x[2])}; elsewhere mother {y[1]}, father {y[2]}' + more(x, y, 5))
    x = tally(by['deletion of 3 or 4'], inside)
    if min(x[1], x[2]) >= 5: print(f'    in the same hotspots, duplications of 3 or 4 (mother {M}, father at most {f}) against deletions of 3 or 4 (mother {x[1]}, father {x[2]}): P <= {most(fisher(M, f, x[1], x[2]))}')
    # US families
    U = {}; seen = {}; other = collections.defaultdict(lambda: collections.defaultdict(set))
    for cohort, sheet in (('SSC', 'S2_SSC_WGS_DNVS'), ('SPARK', 'S3_SPARK_WGS_DNVS')):
        it = rows(turner, sheet); next(it); h = next(it); i = {x: h.index(x) for x in ('sample', 'chromosome', 'genomic_position', 'reference_allele', 'alternate_allele', 'INFO_POO')}; kid = set(); S = collections.defaultdict(set); who = collections.defaultdict(set); lab = {'maternal': 'm', 'paternal': 'f'}; total = traced = 0
        for r in it:
            r += [''] * (len(h) - len(r)); c = r[i['chromosome']]; ref, alt = r[i['reference_allele']], r[i['alternate_allele']]
            if not r[i['sample']]: continue
            kid.add(r[i['sample']])
            if c not in auto: continue
            total += 1; o = lab.get(r[i['INFO_POO']], ''); traced += bool(o)
            s = (c, int(r[i['genomic_position']]), ref + '>' + alt); k = kind(g, c, s[1], ref, alt)
            if k == 'duplication of 3 or 4': S[s] |= set(o); who[s].add(r[i['sample']])
            else: other[k][(cohort,) + s] |= set(o)
        U[cohort] = S; seen[cohort] = kid; N, M, Fa, both = tally(S, inside); y = tally(S, outside)
        print(f'{cohort}: children with calls {len(kid)}, autosomal calls {total}, traced {traced}; duplications of 3 or 4 in hotspots {N}, from {len(set().union(*(who[s] for s in S if s in hot)))} children, mother {M}; elsewhere {y[0]}: mother {y[1]}, father {y[2]}, both parents named {y[3]}')
    print('  children in both sets', len(seen['SSC'] & seen['SPARK']), '; hotspot sites in both', len({s for s in U['SSC'] if s in hot} & set(U['SPARK'])), '; elsewhere', len({s for s in U['SSC'] if s not in hot} & set(U['SPARK'])))
    a = [tally(U[c], inside) for c in U]; b = [tally(U[c], outside) for c in U]; N, M, Fa = (sum(x[i] for x in a) for i in range(3)); Mo, Fo = (sum(x[i] for x in b) for i in (1, 2)); cap = (N + 1) // 3 - M     # US counts below eleven are shown as limits. For hotspots.bed only this is used: fewer than one third of the N + 1 children's duplications were traced
    if not Fa <= cap <= 10: cap = max(Fa, 10)                                  # another list: ten, or the count itself if it is larger
    print(f'both US sets: {N} hotspot duplications, mother {M}, at most {M + cap} traced at all; against an even split P <= {most(tail(M, M + cap))}; elsewhere mother {Mo}, father {Fo}, traced {Mo + Fo}; inside against elsewhere P <= {most(fisher(M, cap, Mo, Fo))} (both with the father at {cap})')
    for c, x in zip(U, a): print(f'  {c} alone, with all {cap} counted in it: mother {x[1]}, against an even split P <= {most(tail(x[1], x[1] + cap))}')
    print('  other changes in the same hotspots, both US sets (mother, father), and elsewhere')
    for k in sorted(other):
        x = tally(other[k], lambda s: s[1:] in hot); y = tally(other[k], lambda s: s[1:] not in hot)
        if x[1] + x[2]: print(f'    {k}: mother {ten(x[1])}, father {ten(x[2])}; elsewhere mother {y[1]}, father {y[2]}' + more(x, y, 11))
if __name__ == '__main__': main(*sys.argv[1:]) if len(sys.argv) == 5 else sys.exit(__doc__)
