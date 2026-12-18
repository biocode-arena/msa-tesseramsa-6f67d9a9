#!/usr/bin/env python3
"""TesseraMSA safety net, used by run.sh only when the compiled aligner cannot
run at all (no compiler, exotic platform, ...).

It follows the same outline as the C++ aligner - UPGMA guide tree from k-mer
distances, then progressive profile-profile alignment with BLOSUM62 scores and
affine gap penalties - but without consistency, posteriors or refinement, so it
is markedly less accurate and quadratic in the number of sequences. For inputs
too large to finish in reasonable time it degrades to a padded (trivially
valid) alignment, which at least preserves the required integrity properties.
"""
import sys

B62 = [
    [4, -1, -2, -2, 0, -1, -1, 0, -2, -1, -1, -1, -1, -2, -1, 1, 0, -3, -2, 0],
    [-1, 5, 0, -2, -3, 1, 0, -2, 0, -3, -2, 2, -1, -3, -2, -1, -1, -3, -2, -3],
    [-2, 0, 6, 1, -3, 0, 0, 0, 1, -3, -3, 0, -2, -3, -2, 1, 0, -4, -2, -3],
    [-2, -2, 1, 6, -3, 0, 2, -1, -1, -3, -4, -1, -3, -3, -1, 0, -1, -4, -3, -3],
    [0, -3, -3, -3, 9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1],
    [-1, 1, 0, 0, -3, 5, 2, -2, 0, -3, -2, 1, 0, -3, -1, 0, -1, -2, -1, -2],
    [-1, 0, 0, 2, -4, 2, 5, -2, 0, -3, -3, 1, -2, -3, -1, 0, -1, -3, -2, -2],
    [0, -2, 0, -1, -3, -2, -2, 6, -2, -4, -4, -2, -3, -3, -2, 0, -2, -2, -3, -3],
    [-2, 0, 1, -1, -3, 0, 0, -2, 8, -3, -3, -1, -2, -1, -2, -1, -2, -2, 2, -3],
    [-1, -3, -3, -3, -1, -3, -3, -4, -3, 4, 2, -3, 1, 0, -3, -2, -1, -3, -1, 3],
    [-1, -2, -3, -4, -1, -2, -3, -4, -3, 2, 4, -2, 2, 0, -3, -2, -1, -2, -1, 1],
    [-1, 2, 0, -1, -3, 1, 1, -2, -1, -3, -2, 5, -1, -3, -1, 0, -1, -3, -2, -2],
    [-1, -1, -2, -3, -1, 0, -2, -3, -2, 1, 2, -1, 5, 0, -2, -1, -1, -1, -1, 1],
    [-2, -3, -3, -3, -2, -3, -3, -3, -1, 0, 0, -3, 0, 6, -4, -2, -2, 1, 3, -1],
    [-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4, 7, -1, -1, -4, -3, -2],
    [1, -1, 1, 0, -1, 0, 0, 0, -1, -2, -2, 0, -1, -2, -1, 4, 1, -3, -2, -2],
    [0, -1, 0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1, 1, 5, -2, -2, 0],
    [-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1, 1, -4, -3, -2, 11, 2, -3],
    [-2, -2, -2, -3, -2, -1, -2, -3, 2, -1, -1, -2, -1, 3, -3, -2, -2, 2, 7, -1],
    [0, -3, -3, -3, -1, -2, -2, -3, -3, 3, 1, -2, 1, -1, -2, -2, 0, -3, -1, 4],
]
ORD = "ARNDCEQGHILKMFPSTWYV"
IDX = {c: i for i, c in enumerate(ORD)}
XI = 20
SC = [row[:] + [-1] for row in B62] + [[-1] * 20 + [1]]
NEG = float("-inf")
GO, GE = 11.0, 1.0


def read_fasta(path):
    names, seqs, nm, cur = [], [], None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line[0] == ">":
                if nm is not None:
                    names.append(nm)
                    seqs.append("".join(cur).upper())
                nm = line[1:].replace(",", " ").split()[0]
                cur = []
            else:
                cur.append(line)
    if nm is not None:
        names.append(nm)
        seqs.append("".join(cur).upper())
    return names, seqs


def encode(s):
    out = []
    for c in s:
        if c in "-.~+#*":
            continue
        out.append(IDX.get(c, XI))
    return out


def kdist(rows):
    n = len(rows)
    vecs = []
    for r in rows:
        d = {}
        k = 3
        for i in range(len(r) - k + 1):
            w = bytes(r[i:i + k])
        d[w] = d.get(w, 0) + 1
        s = float(sum(d.values()) or 1)
        for w in d:
            d[w] /= s
        vecs.append(d)
    D = [[0.0] * n for _ in range(n)]
    for i in range(n):
        vi = vecs[i]
        for j in range(i):
            vj = vecs[j]
            s = 0.0
            for w, v in vi.items():
                o = vj.get(w)
                if o:
                    s += v if v < o else o
            D[i][j] = D[j][i] = max(0.0, 1.0 - s)
    return D


def upgma(D, n):
    """returns the merge list [(leftNode, rightNode)]; node n+k is merge k"""
    node = list(range(n))
    size = [1] * n
    M = [row[:] for row in D]
    act = list(range(n))
    merges = []
    nid = n
    while len(act) > 1:
        best, bi, bj = None, 0, 1
        for x in range(len(act) - 1):
            ix = act[x]
            row = M[ix]
            for y in range(x + 1, len(act)):
                v = row[act[y]]
                if best is None or v < best:
                    best, bi, bj = v, x, y
        i, j = act[bi], act[bj]
        merges.append((node[i], node[j]))
        si, sj = size[i], size[j]
        for t in range(len(act)):
            k = act[t]
            if k == i or k == j:
                continue
            v = (si * M[i][k] + sj * M[j][k]) / float(si + sj)
            M[i][k] = M[k][i] = v
        size[i] = si + sj
        node[i] = nid
        nid += 1
        last = act[-1]
        if bj != len(act) - 1:
            for t in range(len(act)):
                M[bj][t] = M[last][t]
                M[t][bj] = M[t][last]
            size[bj] = size[last]
            node[bj] = node[last]
        act.pop()
    return merges, node[act[0]]


def main():
    if len(sys.argv) < 3:
        sys.stderr.write("usage: fallback.py <in.fasta> <out.afa> [threads]\n")
        return 2
    names, raw = read_fasta(sys.argv[1])
    rows = [encode(s) for s in raw]
    n = len(rows)
    if n == 0:
        return 2
    maxlen = max(len(r) for r in rows)
    width = maxlen
    ok = False
    layout = None
    try:
        if n <= 60 and maxlen * n <= 300000:
            cols = [[[0] * 21 for _ in range(len(r))] for r in rows]
            for i, r in enumerate(rows):
                for k, a in enumerate(r):
                    cols[i][k][a] = 1
            mem = {i: [[(i, k)] for k in range(len(rows[i]))] for i in range(n)}
            merges, root = upgma(kdist(rows), n)
            for idx, (l, r) in enumerate(merges):
                A, B = cols[l], cols[r]
                ca = [sum(v) for v in A]
                cb = [sum(v) for v in B]
                node = n + idx
                mc, mm = [], []
                for a, b in alignPath(A, B, ca, cb):
                    col = [0] * 21
                    m = []
                    if a >= 0:
                        va = A[a]
                        for x in range(21):
                            col[x] += va[x]
                        m.extend(mem[l][a])
                    if b >= 0:
                        vb = B[b]
                        for x in range(21):
                            col[x] += vb[x]
                        m.extend(mem[r][b])
                    mc.append(col)
                    mm.append(m)
                cols.append(mc)
                mem[node] = mm
            layout = mem[root]
            width = len(layout)
            ok = True
    except Exception as exc:  # pragma: no cover
        sys.stderr.write("tessera fallback: %s\n" % exc)
        ok = False
    outrows = []
    if ok:
        for i in range(n):
            outrows.append([-1] * width)
        for c, members in enumerate(layout):
            for (s, r) in members:
                outrows[s][c] = r
    else:
        for r in rows:
            outrows.append(list(range(len(r))) + [-1] * (maxlen - len(r)))
        width = maxlen
    with open(sys.argv[2], "w") as f:
        for i, nm in enumerate(names):
            f.write(">%s\n" % nm)
            s = "".join("-" if v < 0 else (ORD + "X")[rows[i][v]]
                        for v in outrows[i])
            for k in range(0, len(s), 60):
                f.write(s[k:k + 60] + "\n")
    return 0


def alignPath(A, B, ca, cb):
    p, q = len(A), len(B)
    if p == 0:
        return [(-1, j) for j in range(q)]
    if q == 0:
        return [(i, -1) for i in range(p)]
    U = []
    for i in range(p):
        ai = A[i]
        u = [0.0] * 21
        for a in range(21):
            x = ai[a]
            if x:
                sa = SC[a]
                for b in range(21):
                    u[b] += x * sa[b]
        U.append(u)
    S = [[0.0] * q for _ in range(p)]
    for i in range(p):
        ui = U[i]
        for j in range(q):
            bj = B[j]
            s = 0.0
            for b in range(21):
                if bj[b]:
                    s += ui[b] * bj[b]
            S[i][j] = s / ((ca[i] or 1) * (cb[j] or 1))
    M = [[NEG] * (q + 1) for _ in range(p + 1)]
    X = [[NEG] * (q + 1) for _ in range(p + 1)]
    Y = [[NEG] * (q + 1) for _ in range(p + 1)]
    tM = [[0] * (q + 1) for _ in range(p + 1)]
    tX = [[0] * (q + 1) for _ in range(p + 1)]
    tY = [[0] * (q + 1) for _ in range(p + 1)]
    M[0][0] = 0.0
    for i in range(1, p + 1):
        v = -GO if i == 1 else Y[i - 1][0] - GE
        Y[i][0] = v
        M[i][0] = v
        tY[i][0] = 1 if i > 1 else 0
        for j in range(1, q + 1):
            if i == 1:
                v = -GO if j == 1 else X[0][j - 1] - GE
                X[0][j] = v
                M[0][j] = v
                tX[0][j] = 1 if j > 1 else 0
            a = M[i - 1][j - 1]
            c = 0
            if X[i - 1][j - 1] > a:
                a, c = X[i - 1][j - 1], 1
            if Y[i - 1][j - 1] > a:
                a, c = Y[i - 1][j - 1], 2
            M[i][j] = a + S[i - 1][j - 1]
            tM[i][j] = c
            x = X[i][j - 1] - GE
            c = 1
            if M[i][j - 1] - GO > x:
                x, c = M[i][j - 1] - GO, 0
            if Y[i][j - 1] - GO > x:
                x, c = Y[i][j - 1] - GO, 2
            X[i][j] = x
            tX[i][j] = c
            y = Y[i - 1][j] - GE
            c = 2
            if M[i - 1][j] - GO > y:
                y, c = M[i - 1][j] - GO, 0
            if X[i - 1][j] - GO > y:
                y, c = X[i - 1][j] - GO, 1
            Y[i][j] = y
            tY[i][j] = c
    i, j = p, q
    st = 0
    best = M[i][j]
    if X[i][j] > best:
        st, best = 1, X[i][j]
    if Y[i][j] > best:
        st, best = 2, Y[i][j]
    path = []
    while i > 0 or j > 0:
        if i > 0 and j > 0:
            if st == 0:
                path.append((i - 1, j - 1))
                st = tM[i][j]
                i -= 1
                j -= 1
            elif st == 1:
                path.append((-1, j - 1))
                st = tX[i][j]
                j -= 1
            else:
                path.append((i - 1, -1))
                st = tY[i][j]
                i -= 1
        elif i > 0:
            path.append((i - 1, -1))
            i -= 1
        else:
            path.append((-1, j - 1))
            j -= 1
    path.reverse()
    return path


if __name__ == "__main__":
    sys.exit(main())
