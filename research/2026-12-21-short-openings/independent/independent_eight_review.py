"""Independent exact controls for short openings; standard library only.

Usage: python3 independent_eight_review.py blocks.json tables.json tables2.json
Input files are externally retrieved numerical assumptions, not proved here.
No source corpus or personal paths are embedded in this program.
"""
from fractions import Fraction as F
from itertools import combinations
from math import ceil
from pathlib import Path
import argparse
import json


def require(ok, message):
    if not ok:
        raise ValueError(message)


def certify_rows(rows, tables):
    for row in rows:
        if len(row) == 1:
            require(row == [1], 'invalid singleton')
            continue
        r, h, c = row
        witnesses = [t.get(str(r), {}).get(str(h), {}) for t in tables]
        require(any(w.get('B') == c and 'cyc' not in w.get('src', 'cyc')
                    for w in witnesses), f'missing universal row {row}')


def run_rows(height, rows):
    total = 0
    count = 0
    trace = []
    prefixes = []
    for row in rows:
        entry = height
        if len(row) == 1:
            r, c = 1, ceil(height)
        else:
            r, admission, c = row
            require(height <= admission, f'entry height {height} exceeds {row}')
        # A prefix ending inside this row costs no more than the full row.
        # This includes a last block ending during its even descent.
        prefixes += [total+c]*r
        count += r
        total += c
        height += F(117*c, 200)-r
        trace.append(dict(row=row, entry=str(entry), exit=str(height),
                          rises=count, score=total))
    require(len(prefixes) == count and max(prefixes) == total, 'prefix coverage')
    return count, total, height, trace


def residue(bits):
    mod = 1 << len(bits)
    a = 0
    ans = 0
    for t, b in enumerate(bits):
        if b:
            a += 1
            ans -= (1 << t)*pow(3, -a, mod)
    return ans % mod


def change_residue(dates, N):
    mod = 1 << N
    a = 0
    last = 0
    odd = True
    ans = -1
    for j, t in enumerate(dates):
        if odd:
            a += t-last
        ans += (-1 if j % 2 else 1)*(1 << t)*pow(3, -a, mod)
        odd = not odd
        last = t
    return ans % mod


def small_join(N=15, B=10, max_changes=6):
    # Enumerate complete change words, independently of recursive list code.
    # Use two deliberately different cuts; compare raw modular joins with
    # direct Collatz enumeration. Extra pairs are allowed.
    mod, width = 1 << N, 1 << B
    want = set()
    words = []
    for r in range(max_changes+1):
        for ds in combinations(range(1, N), r):
            bits = []
            val = 1
            for t in range(N):
                if t in ds:
                    val ^= 1
                bits.append(val)
            x = residue(bits)
            require(x == change_residue(ds, N), 'inverse identity')
            if 0 < x < width:
                want.add(x)
            words.append((ds, x))
    direct = set()
    for x in range(1, width, 2):
        y = x
        bits = []
        for _ in range(N):
            bits.append(y % 2)
            y = (3*y+1)//2 if y % 2 else y//2
        r = sum(a != b for a, b in zip(bits, bits[1:]))
        if r <= max_changes:
            direct.add(x)
    require(want == direct, 'direct versus inverse word enumeration')
    counts = []
    for scheme in range(2):
        left, right = {}, {}
        for ds, x in words:
            r = len(ds)
            cuts = [N-1]+[(N-1)*(r+1-j)//(r+1) for j in range(1,r+1)]+[0]
            if scheme:
                cuts = [N-1]+[max(0,c-2) for c in cuts[1:-1]]+[0]
            # Largest admitted change is an actual covering cut.
            j = max([0]+[i for i,t in enumerate(ds,1) if t <= cuts[i]])
            require(j == r or ds[j] > cuts[j+1], 'cut coverage')
            b = sum((1 if i % 2 == 0 else -1)*t for i,t in enumerate(ds[:j]))
            key = r, j, b
            # Construct the two sums directly from the word, no recursions.
            a = 0
            prev = 0
            terms = []
            for i,t in enumerate(ds):
                if i % 2 == 0:
                    a += t-prev
                terms.append((1 if i % 2 == 0 else -1)*(1<<t)*pow(3,-a,mod))
                prev = t
            left.setdefault(key,set()).add((-1+sum(terms[:j])) % mod)
            right.setdefault(key,set()).add(-sum(terms[j:]) % mod)
        got = set()
        for key, xs in left.items():
            buckets = {}
            for y in right[key]:
                buckets.setdefault(y//width,[]).append(y)
            for x in xs:
                tag = x//width
                for near in (tag,(tag-1) % (mod//width)):
                    for y in buckets.get(near,[]):
                        z = (x-y) % mod
                        if 0 < z < width:
                            got.add(z)
        require(want <= got, 'join missing direct seed')
        counts.append(dict(scheme=scheme,want=len(want),joined=len(got)))
    # Positive wraparound: removing predecessor buckets loses this seed.
    x,y = 3,mod-5
    require((x-y)%mod == 8 and x//width != y//width, 'wraparound control')
    # A parity-change sign corruption must be caught by direct inverse values.
    require(change_residue((2,5),N) != (-1+(1<<2)*pow(3,-2,mod)+(1<<5)*pow(3,-2,mod))%mod,
            'corrupted sign control')
    return dict(words=len(words), direct_seeds=len(direct), joins=counts)


def main():
    p=argparse.ArgumentParser()
    p.add_argument('rows')
    p.add_argument('tables',nargs='+')
    args=p.parse_args()
    rows=json.loads(Path(args.rows).read_text())
    tables=[json.loads(Path(t).read_text()) for t in args.tables]
    for seq in rows[:2]:
        certify_rows(seq,tables)
    certify_rows([[6,136,165]],tables)
    # Negative controls exercise provenance checks, including cycle substitution.
    # Remove a genuinely required row: a missing table entry must fail.
    missing = json.loads(json.dumps(tables))
    for table in missing:
        table.get('6', {}).pop('136', None)
    try:
        certify_rows([[6,136,165]], missing)
    except ValueError:
        pass
    else:
        raise ValueError('missing universal row accepted')
    for bad in ([[6,136,164]],[[6,136,157]]):
        try:
            certify_rows(bad,tables)
        except ValueError:
            pass
        else:
            raise ValueError('invalid row accepted')
    D1=127332079089113630849
    D2=812889847168844958
    first=run_rows(F(191),rows[0]);second=run_rows(F(80),rows[1])
    require(first[:2] == (146,D1) and second[:2] == (146,D2), 'base rows')
    require(rows[1][:2] == [[7,80,109],[4,138,156]], 'ordered opening')
    target=F(8961,40)
    tail=run_rows(target,rows[1][2:])
    require(tail[:2] == (135,D2-265), '135-rise tail')
    A=F(317,200)
    crude8=ceil(74*sum(A**j for j in range(8)))
    require(crude8==4913, 'eight-rise crude score')
    require(F(267,2)-6+F(117*165,200)==target, 'six-rise transfer')
    require(F(267,2)<136, 'six-rise admission')
    opening_score=crude8+165
    newscore=opening_score+tail[1]
    require(newscore==D2+4813, 'new row')
    # Each partial opening costs <= the full opening, and each tail prefix
    # costs <= the full tail. The two regimes together cover all 149 rises.
    require(crude8<=opening_score<=newscore, 'partial opening')
    D=newscore
    for t in range(149,161):
        D += ceil(F(74-t)+F(117*D,200))
    final=D+10**9
    require(final==204353884729298299958, 'terminal cap')
    require(74+F(117*101,200)<F(267,2), '102 odd steps necessary')
    require(84*A<F(267,2), 'H7 above 84')
    require(F(101,2**75)<F(1,10**15), 'even correction margin')
    require(200*F(2,10**15)<1, 'integer pruning margin')
    out=dict(status='PASS, conditional on supplied universal rows',D1=D1,D2=D2,
             tail_rises=tail[0],tail_score=tail[1],tail_trace=tail[3],
             prefix_counts=[146,146,135,149],local162_final_cap=final,
             independent_small_controls=small_join())
    print(json.dumps(out,indent=2))

if __name__=='__main__':
    main()
