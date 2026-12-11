import json
import sys
import subprocess
import statistics

def failed(t):
    return t.get('meshing_failed', False)

def readData(pairs, side):
    keys = {"min tet angle": ('angles_tet', 0), "max tet angle": ('angles_tet', 1),
            "min trig angle": ('angles_trig', 0), "max trig angle": ('angles_trig', 1)}
    data = {k: [] for k in keys}
    for f, i, t1, t2 in pairs:
        t = (t1, t2)[side]
        if t['total_badness'] > 0.0:
            for k, (key, j) in keys.items():
                if key in t:
                    data[k].append(t[key][j])
    return data

def relDiffs(pairs, key):
    return [(f, i, t1[key], t2[key], 100.0 * (t2[key] - t1[key]) / t1[key])
            for f, i, t1, t2 in pairs if t1[key] > 0 and t2[key] > 0]

import matplotlib.pyplot as plt

ref = 'master'
if len(sys.argv)>1:
    ref = sys.argv[1]

res = subprocess.run(['git','show','{}:./results.json'.format(ref)], capture_output=True)
s = json.loads(res.stdout.decode())

if len(sys.argv) > 2:
    ref2 = sys.argv[2]
    res = subprocess.run(['git','show','{}:./results.json'.format(ref2)], capture_output=True)
    s2 = res.stdout.decode()
else:
    ref2 = 'current'
    s2 = open('results.json','r').read()
s2 = json.loads(s2)

pairs = []
new_failures = []
fixed_failures = []
for f in s:
    if f not in s2 or f == 'cylinder.geo':
        continue
    for i, (t1, t2) in enumerate(zip(s[f], s2[f])):
        if failed(t1) and failed(t2):
            continue
        if failed(t2):
            new_failures.append(f"{f} [{i}]")
        elif failed(t1):
            fixed_failures.append(f"{f} [{i}]")
        else:
            pairs.append((f, i, t1, t2))

data = readData(pairs, 0)
data2 = readData(pairs, 1)

w = 90
GREEN = '\033[92m'
RED = '\033[91m'
RESET = '\033[0m'

for name in new_failures:
    print(f"{RED}new failure: {name}{RESET}")
for name in fixed_failures:
    print(f"{GREEN}fixed failure: {name}{RESET}")

for label, key in [('badness', 'total_badness'), ('ntrigs', 'ne2d')]:
    for f, i, v1, v2, diff in relDiffs(pairs, key):
        if v2 > 1.2 * v1:
            print(f"{RED}{label} {f} [{i}] got worse:  {v1} -> {v2}".ljust(w) + f"{diff:+.2f}%" + RESET)
        if v2 < 0.8 * v1:
            print(f"{GREEN}{label} {f} [{i}] got better: {v1} -> {v2}".ljust(w) + f"{diff:+.2f}%" + RESET)

fig = plt.figure(figsize=(18, 7))
for i, d in enumerate(['min trig angle', 'min tet angle', 'max trig angle', 'max tet angle']):
    plt.subplot(2, 5, i + 1)
    plt.title(d)
    if len(data[d]) == 0 or len(data2[d]) == 0:
        continue

    plt.violinplot([data[d], data2[d]], showmedians=True)
    med = statistics.median(data[d])
    plt.hlines(med, 1, 2, linestyle='dotted')
    plt.xticks([1, 2], [ref, ref2])

for i, (d, key) in enumerate([('badness', 'total_badness'), ('#edges', 'ne1d'), ('#trigs', 'ne2d'), ('#tets', 'ne3d')]):
    plt.subplot(2, 5, 6 + i)
    plt.title('difference ' + d + ' (in %)')
    plt.boxplot([diff for *_, diff in relDiffs(pairs, key)])
    plt.hlines(0.0, 0.5, 1.5, linestyle='dotted')
    plt.xticks([])

for row, (title, names, color) in enumerate([('new failures', new_failures, 'red'),
                                             ('fixed failures', fixed_failures, 'green')]):
    ax = plt.subplot(2, 5, 5 + 5 * row)
    ax.axis('off')
    ax.set_title(f"{title}: {len(names)}", color=color)
    ax.text(0, 1, '\n'.join(names), va='top', family='monospace', fontsize=8, transform=ax.transAxes)

plt.tight_layout()

# plt.savefig('comparison.png', dpi=100)
plt.show()
