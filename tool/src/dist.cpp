// TesseraMSA - distance estimation and guide tree
#include "common.h"

// reduced alphabet: 0 aliphatic, 1 aromatic, 2 positive, 3 negative,
// 4 polar/small, 5 proline, 6 unknown
static const uint8_t RED[NA] = {0, 2, 4, 3, 4, 4, 3, 4, 2, 0,
                                0, 2, 0, 1, 5, 4, 4, 1, 1, 0, 6};
static const int RK = 4;      // k-mer length
static const int RNK = 2401;  // 7^4

static void kmerProfile(const Seqs &S, int i, float *out) {
  memset(out, 0, sizeof(float) * RNK);
  const uint8_t *sq = S.s[i].data();
  int L = S.len[i];
  if (L < RK) { out[0] = 1.0f; return; }
  int mask = 1;
  for (int k = 1; k < RK; k++) mask *= 7;
  int code = 0;
  for (int k = 0; k < RK; k++) code = code * 7 + RED[sq[k]];
  out[code] += 1.0f;
  double tot = 1.0;
  for (int k = RK; k < L; k++) {
    code = (code % mask) * 7 + RED[sq[k]];
    out[code] += 1.0f;
    tot += 1.0;
  }
  float inv = (float)(1.0 / tot);
  for (int c = 0; c < RNK; c++) out[c] *= inv;
}

void kmerDistances(const Seqs &S, std::vector<float> &D) {
  const int n = S.n;
  std::vector<float> pf((size_t)n * RNK);
#pragma omp parallel for schedule(dynamic, 4)
  for (int i = 0; i < n; i++) kmerProfile(S, i, &pf[(size_t)i * RNK]);
  D.assign((size_t)n * n, 0.0f);
#pragma omp parallel for schedule(dynamic, 4)
  for (int i = 0; i < n; i++) {
    const float *a = &pf[(size_t)i * RNK];
    float *di = &D[(size_t)i * n];
    for (int j = 0; j <= i; j++) {
      const float *b = &pf[(size_t)j * RNK];
      float s = 0.0f;
      for (int c = 0; c < RNK; c++) s += (a[c] < b[c] ? a[c] : b[c]);
      float d = 1.0f - s;
      if (d < 0.0f) d = 0.0f;
      di[j] = d;
    }
  }
  for (int i = 0; i < n; i++)
    for (int j = 0; j < i; j++) D[(size_t)i * n + j] = D[(size_t)j * n + i];
}

// ----------------------------------------------------------- exact pairwise
// End-gap-free global alignment of two sequences with BLOSUM62 + affine gaps.
float pairAlign(const Seqs &S, int a, int b, const Params &P,
                std::vector<int32_t> *pa, std::vector<int32_t> *pb,
                int *nmatch, int *ncols) {
  const int p = S.len[a], q = S.len[b];
  const uint8_t *xa = S.s[a].data(), *xb = S.s[b].data();
  std::vector<float> cell((size_t)p * q);
  for (int i = 0; i < p; i++) {
    const int *bi = BSi[xa[i]];
    float *ci = &cell[(size_t)i * q];
    for (int j = 0; j < q; j++) ci[j] = (float)bi[xb[j]];
  }
  std::vector<float> openA(q, -P.gopair), openB(p, -P.gopair);
  Path path;
  float score = 0.0f;
  affineDP(p, q, cell, openA, openB, P.gepair, P.pairFreeEnds != 0, path,
           &score);
  int m = 0, nc = 0;
  if (pa) pa->clear();
  if (pb) pb->clear();
  for (size_t k = 0; k < path.a.size(); k++) {
    int32_t i = path.a[k], j = path.b[k];
    if (i >= 0 && j >= 0) {
      nc++;
      if (xa[i] == xb[j]) m++;
      if (pa) { pa->push_back(i); pb->push_back(j); }
    }
  }
  if (nmatch) *nmatch = m;
  if (ncols) *ncols = nc;
  return score;
}

void pairDistances(const Seqs &S, const Params &P, std::vector<float> &D) {
  const int n = S.n;
  D.assign((size_t)n * n, 0.0f);
#pragma omp parallel for schedule(guided, 4)
  for (int a = 1; a < n; a++) {
    for (int b = 0; b < a; b++) {
      int nm = 0, nc = 0;
      pairAlign(S, a, b, P, NULL, NULL, &nm, &nc);
      double len = 0.5 * (double)(S.len[a] + S.len[b]);
      double pid = (len > 0) ? (double)nm / len : 0.0;
      if (pid > 1.0) pid = 1.0;
      float d = (float)(1.0 - pid);
      if (d < 0.0005f) d = 0.0005f;
      D[(size_t)a * n + b] = d;
      D[(size_t)b * n + a] = d;
    }
  }
}

// ------------------------------------------------------------------- UPGMA
void upgma(const std::vector<float> &D, int n, std::vector<int32_t> &left,
           std::vector<int32_t> &right, std::vector<float> *height) {
  std::vector<float> dm((size_t)n * n);
  memcpy(dm.data(), D.data(), sizeof(float) * (size_t)n * n);
  std::vector<int32_t> cid(n), sz(n);
  for (int i = 0; i < n; i++) { cid[i] = i; sz[i] = 1; }
  left.resize(n - 1);
  right.resize(n - 1);
  std::vector<float> hgt;
  if (height) hgt.assign(2 * n - 1, 0.0f);
  std::vector<float> tmp(n);
  int active = n;
  int next = n;
  while (active > 1) {
    float best = 1e30f;
    int bi = 0, bj = 1;
    for (int i = 0; i < active - 1; i++) {
      const float *di = &dm[(size_t)i * n];
      for (int j = i + 1; j < active; j++) {
        float v = di[j];
        if (v < best) { best = v; bi = i; bj = j; }
      }
    }
    int ni = cid[bi], nj = cid[bj];
    int node = next++;
    left[node - n] = ni;
    right[node - n] = nj;
    int si = sz[bi], sj = sz[bj];
    float isz = 1.0f / (float)(si + sj);
    for (int t = 0; t < active; t++) {
      if (t == bi || t == bj) { tmp[t] = 0.0f; continue; }
      tmp[t] = ((float)si * dm[(size_t)bi * n + t] +
                (float)sj * dm[(size_t)bj * n + t]) * isz;
    }
    for (int t = 0; t < active; t++) {
      if (t == bi || t == bj) continue;
      dm[(size_t)bi * n + t] = tmp[t];
      dm[(size_t)t * n + bi] = tmp[t];
    }
    sz[bi] = si + sj;
    cid[bi] = node;
    if (height) {
      float hi = hgt[ni], hj = hgt[nj];
      hgt[node] = 0.5f * ((best - hi) + (best - hj)) + std::max(hi, hj);
      if (hgt[node] < std::max(hi, hj)) hgt[node] = std::max(hi, hj);
    }
    int last = active - 1;
    if (bj != last) {
      for (int t = 0; t < active; t++) {
        dm[(size_t)bj * n + t] = dm[(size_t)last * n + t];
        dm[(size_t)t * n + bj] = dm[(size_t)t * n + last];
      }
      cid[bj] = cid[last];
      sz[bj] = sz[last];
    }
    active = last;
  }
  if (height) *height = hgt;
}

// average distance from cluster i to the whole active set (for tree rooting use)

// ------------------------------------------------- consistency support matrix
// For every triple (i,j,k) count residues of k that are aligned to residues of
// both i and j; that number supports the homology of the i-j pair.
void consSupport(const Seqs &S, const Library &L, std::vector<float> &D) {
  const int n = S.n;
  D.assign((size_t)n * n, 0.0f);
  // for each sequence k and each residue of k: how many sequences have a
  // residue aligned to it (and, for pairs, we need the product over pairs)
#pragma omp parallel for schedule(dynamic, 4)
  for (int k = 0; k < n; k++) {
    // deg[x] = number of residues of k aligned to some residue of x
    std::vector<int32_t> deg(n, 0);
    for (size_t t = 0; t < L.ent[k].size(); t++) {
      int32_t e = L.ent[k][t];
      int a = L.xa[e], b = L.ya[e];
      int other = (a == k) ? b : a;
      const int32_t *pk = (a == k) ? &L.pa[L.off[e]] : &L.pb[L.off[e]];
      std::vector<char> seen(S.len[k], 0);
      int cn = L.cnt[e];
      for (int u = 0; u < cn; u++) seen[pk[u]] = 1;
      int c = 0;
      for (int r = 0; r < S.len[k]; r++) c += seen[r] ? 1 : 0;
      deg[other] = c;
    }
    // each residue of k that is aligned in x and in y supports the pair (x,y)
    // approximate by the product deg[x]*deg[y] restricted to the same residue
    // -> do it exactly: walk residues of k and their partners
    std::vector<std::vector<int32_t> > part(n);
    for (size_t t = 0; t < L.ent[k].size(); t++) {
      int32_t e = L.ent[k][t];
      int a = L.xa[e], b = L.ya[e];
      int other = (a == k) ? b : a;
      const int32_t *pk = (a == k) ? &L.pa[L.off[e]] : &L.pb[L.off[e]];
      std::vector<int32_t> &v = part[other];
      int cn = L.cnt[e];
      for (int u = 0; u < cn; u++) v.push_back(pk[u]);
      std::sort(v.begin(), v.end());
    }
    std::vector<int32_t> at(n, 0);
    std::vector<char> active;
    for (int i = 0; i < n; i++)
      if (!part[i].empty()) active.push_back((char)i);
    std::vector<int32_t> cntA(S.len[k] + 1, 0);
    // for every residue of k, the set of sequences aligned to it is tiny; use
    // a per-residue list instead of the full cross product
    std::vector<std::vector<int32_t> > res(n);  // per sequence, list of counts
    for (int r = 0; r < S.len[k]; r++) cntA[r] = 0;
    for (size_t t = 0; t < active.size(); t++) {
      int x = active[t];
      const std::vector<int32_t> &v = part[x];
      for (size_t u = 0; u < v.size(); u++) cntA[v[u]]++;
    }
    for (size_t t = 0; t < active.size(); t++) {
      int x = active[t];
      const std::vector<int32_t> &vx = part[x];
      // residues of k aligned to x
      std::vector<int32_t> iset;
      iset.reserve(vx.size());
      for (size_t u = 0; u < vx.size(); u++)
        if (u + 1 == vx.size() || vx[u + 1] != vx[u]) iset.push_back(vx[u]);
      for (size_t u2 = t + 1; u2 < active.size(); u2++) {
        int y = active[u2];
        const std::vector<int32_t> &vy = part[y];
        // intersection size
        size_t i1 = 0, i2 = 0;
        int c = 0;
        while (i1 < iset.size() && i2 < vy.size()) {
          if (iset[i1] == vy[i2]) { c++; i1++; i2++; }
          else if (iset[i1] < vy[i2]) i1++;
          else i2++;
        }
        if (c > 0) {
          double norm = 0.5 * (double)(S.len[x] + S.len[y]);
          float v = (float)((double)c / norm);
#pragma omp atomic
          D[(size_t)x * n + y] += v;
        }
      }
      for (size_t u = 0; u < vx.size(); u++) cntA[vx[u]]--;
      (void)cntA;
    }
  }
  // convert support to distance
  int npairs = std::max(1, n - 2);
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < n; j++) {
      if (i == j) { D[(size_t)i * n + j] = 0.0f; continue; }
      double v = D[(size_t)i * n + j] / (double)npairs;
      if (v > 1.0) v = 1.0;
      float d = (float)(1.0 - v);
      if (d < 0.0005f) d = 0.0005f;
      D[(size_t)i * n + j] = d;
    }
  }
}

void knnPairs(const std::vector<float> &D, int n, int k,
              std::vector<std::pair<int, int> > &out) {
  out.clear();
  std::vector<char> taken((size_t)n * n, 0);
  for (int a = 0; a < n; a++) {
    const float *da = &D[(size_t)a * n];
    // partial selection of the k smallest
    std::vector<std::pair<float, int> > v;
    for (int b = 0; b < n; b++) {
      if (b == a) continue;
      float d = da[b];
      if ((int)v.size() < k) {
        v.push_back(std::make_pair(d, b));
        std::push_heap(v.begin(), v.end(), std::greater<std::pair<float, int> >());
      } else if (d < v[0].first) {
        std::pop_heap(v.begin(), v.end(), std::greater<std::pair<float, int> >());
        v.back() = std::make_pair(d, b);
        std::push_heap(v.begin(), v.end(), std::greater<std::pair<float, int> >());
      }
    }
    for (size_t t = 0; t < v.size(); t++) {
      int b = v[t].second;
      int hi = std::max(a, b), lo = std::min(a, b);
      if (taken[(size_t)hi * n + lo]) continue;
      taken[(size_t)hi * n + lo] = 1;
      out.push_back(std::make_pair(hi, lo));
    }
  }
}
