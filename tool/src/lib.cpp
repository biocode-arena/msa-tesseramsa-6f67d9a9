// TesseraMSA - pairwise alignment library used for consistency
#include "common.h"

void buildLibrary(const Seqs &S, const Params &P, const std::vector<float> &D,
                  bool allPairs, int k, Library &L) {
  const int n = S.n;
  L.clear();
  L.n = n;
  L.ent.assign(n, std::vector<int32_t>());
  std::vector<std::pair<float, int32_t> > cand;
  cand.reserve(allPairs ? (size_t)n * (n - 1) / 2 : (size_t)n * k);
  if (allPairs) {
    for (int a = 1; a < n; a++)
      for (int b = 0; b < a; b++)
        cand.push_back(std::make_pair(D[(size_t)a * n + b], (int32_t)a * n + b));
  } else {
    // k nearest neighbours of every sequence
    std::vector<char> taken((size_t)n * n, 0);
    for (int a = 0; a < n; a++) {
      const float *da = &D[(size_t)a * n];
      std::vector<std::pair<float, int> > v;
      v.reserve(k);
      for (int b = 0; b < n; b++) {
        if (b == a) continue;
        float d = da[b];
        if ((int)v.size() < k) {
          v.push_back(std::make_pair(d, b));
          std::push_heap(v.begin(), v.end(),
                         std::greater<std::pair<float, int> >());
        } else if (d < v[0].first) {
          std::pop_heap(v.begin(), v.end(),
                        std::greater<std::pair<float, int> >());
          v.back() = std::make_pair(d, b);
          std::push_heap(v.begin(), v.end(),
                         std::greater<std::pair<float, int> >());
        }
      }
      for (size_t t = 0; t < v.size(); t++) {
        int b = v[t].second;
        int hi = std::max(a, b), lo = std::min(a, b);
        if (taken[(size_t)hi * n + lo]) continue;
        taken[(size_t)hi * n + lo] = 1;
        cand.push_back(std::make_pair(v[t].first, hi * n + lo));
      }
    }
  }
  std::sort(cand.begin(), cand.end());
  double deadline = P.t0 + 0.40 * P.budget;
  {
    double h = nowSec() + 0.5 * std::max(3.0, P.left());
    if (h < deadline) deadline = h;
  }
  // parallel: compute alignments into per-thread buffers, then pack
  const int nT = std::max(1, (int)cand.size());
  std::vector<std::vector<int32_t> > opa(nT), opb(nT);
  std::vector<int32_t> oCnt(nT, -1), oNm(nT, 0), oNc(nT, 0);
#pragma omp parallel for schedule(dynamic, 4)
  for (int t = 0; t < nT; t++) {
    if (nowSec() > deadline) continue;
    int a = cand[t].second / n, b = cand[t].second % n;
    int nm = 0, nc = 0;
    pairAlign(S, a, b, P, &opa[t], &opb[t], &nm, &nc);
    oCnt[t] = (int32_t)opa[t].size();
    oNm[t] = nm;
    oNc[t] = nc;
  }
  size_t total = 0;
  for (int t = 0; t < nT; t++) total += (oCnt[t] > 0 ? (size_t)oCnt[t] : 0);
  L.pa.reserve(total);
  L.pb.reserve(total);
  for (int t = 0; t < nT; t++) {
    if (oCnt[t] <= 0) continue;
    int a = cand[t].second / n, b = cand[t].second % n;
    int32_t id = (int32_t)L.xa.size();
    L.xa.push_back(a);
    L.ya.push_back(b);
    L.off.push_back((int32_t)L.pa.size());
    L.cnt.push_back(oCnt[t]);
    L.nm.push_back(oNm[t]);
    // normalise each library alignment to about one unit per residue pair
    float ww = (oNc[t] > 0) ? (float)oNm[t] / (float)oNc[t] : 1.0f;
    if (ww < 0.05f) ww = 0.05f;
    L.w.push_back(ww);
    L.pa.insert(L.pa.end(), opa[t].begin(), opa[t].end());
    L.pb.insert(L.pb.end(), opb[t].begin(), opb[t].end());
    const uint8_t *sa = S.s[a].data(), *sb = S.s[b].data();
    for (int k = 0; k < oCnt[t]; k++) {
      int v = 127;
      if (P.pwmode) {
        v = BSi[sa[opa[t][k]]][sb[opb[t][k]]];
        if (v < 0) v = 0;
        if (P.pwmode == 2) v = (int)((float)v * ww);
        v = v * 127 / 11;
        if (v > 127) v = 127;
      }
      L.pw.push_back((int8_t)v);
    }
    L.ent[a].push_back(id);
    L.ent[b].push_back(id);
  }
  sortLibrary(L);
  if (P.verbose)
    fprintf(stderr, "tessera: library %zu entries, %zu residue pairs\n",
            L.numEntries(), L.numPairs());
}

// library from an explicit pair list (k nearest neighbours)
void buildLibraryPairs(const Seqs &S, const Params &P,
                       const std::vector<float> &D,
                       const std::vector<std::pair<int, int> > &pairs,
                       Library &L) {
  const int n = S.n;
  L.clear();
  L.n = n;
  L.ent.assign(n, std::vector<int32_t>());
  std::vector<std::pair<float, int32_t> > cand;
  cand.reserve(pairs.size());
  for (size_t i = 0; i < pairs.size(); i++) {
    int a = pairs[i].first, b = pairs[i].second;
    cand.push_back(std::make_pair(D[(size_t)a * n + b], (int32_t)a * n + b));
  }
  std::sort(cand.begin(), cand.end());
  double deadline = P.t0 + 0.40 * P.budget;
  {
    double h = nowSec() + 0.5 * std::max(3.0, P.left());
    if (h < deadline) deadline = h;
  }
  const int nT = (int)cand.size();
  std::vector<std::vector<int32_t> > opa(nT), opb(nT);
  std::vector<int32_t> oCnt(nT, -1), oNm(nT, 0), oNc(nT, 0);
#pragma omp parallel for schedule(dynamic, 4)
  for (int t = 0; t < nT; t++) {
    if (nowSec() > deadline) continue;
    int a = cand[t].second / n, b = cand[t].second % n;
    int nm = 0, nc = 0;
    pairAlign(S, a, b, P, &opa[t], &opb[t], &nm, &nc);
    oCnt[t] = (int32_t)opa[t].size();
    oNm[t] = nm;
    oNc[t] = nc;
  }
  for (int t = 0; t < nT; t++) {
    if (oCnt[t] <= 0) continue;
    int a = cand[t].second / n, b = cand[t].second % n;
    int32_t id = (int32_t)L.xa.size();
    L.xa.push_back(a);
    L.ya.push_back(b);
    L.off.push_back((int32_t)L.pa.size());
    L.cnt.push_back(oCnt[t]);
    L.nm.push_back(oNm[t]);
    float ww = (oNc[t] > 0) ? (float)oNm[t] / (float)oNc[t] : 1.0f;
    if (ww < 0.05f) ww = 0.05f;
    L.w.push_back(ww);
    L.pa.insert(L.pa.end(), opa[t].begin(), opa[t].end());
    L.pb.insert(L.pb.end(), opb[t].begin(), opb[t].end());
    const uint8_t *sa = S.s[a].data(), *sb = S.s[b].data();
    for (int k = 0; k < oCnt[t]; k++) {
      int v = 127;
      if (P.pwmode) {
        v = BSi[sa[opa[t][k]]][sb[opb[t][k]]];
        if (v < 0) v = 0;
        if (P.pwmode == 2) v = (int)((float)v * ww);
        v = v * 127 / 11;
        if (v > 127) v = 127;
      }
      L.pw.push_back((int8_t)v);
    }
    L.ent[a].push_back(id);
    L.ent[b].push_back(id);
  }
}

// append every entry of `add` to `base` (used to mix pairwise and pinned
// profile evidence in one consistency library)
void appendLibrary(Library &base, const Library &add) {
  const int32_t off = (int32_t)base.xa.size();
  const size_t m = add.xa.size();
  for (size_t e = 0; e < m; e++) {
    base.xa.push_back(add.xa[e]);
    base.ya.push_back(add.ya[e]);
    base.off.push_back((int32_t)base.pa.size());
    base.cnt.push_back(add.cnt[e]);
    base.nm.push_back(add.nm[e]);
    base.w.push_back(add.w[e]);
    for (int k = 0; k < add.cnt[e]; k++) {
      base.pa.push_back(add.pa[add.off[e] + k]);
      base.pb.push_back(add.pb[add.off[e] + k]);
      base.pw.push_back(add.pw[add.off[e] + k]);
    }
  }
  for (int i = 0; i < add.n; i++)
    for (size_t t = 0; t < add.ent[i].size(); t++)
      base.ent[i].push_back(off + add.ent[i][t]);
}

// development diagnostic: build the library from the core columns of a
// reference alignment (an oracle consistency source)
int oracleLibrary(const Seqs &S, const Params &P, const char *refFile,
                  std::vector<float> &D, Library &L) {
  std::vector<std::vector<int32_t> > rows;
  int rc = loadAlnCase(refFile, S, rows);
  if (rc) return rc;
  const int n = S.n;
  int width = (int)rows[0].size();
  // core columns: no lowercase letters present
  L.clear();
  L.n = n;
  L.ent.assign(n, std::vector<int32_t>());
  D.assign((size_t)n * n, -1.0f);
  std::vector<std::vector<int32_t> > pabuff((size_t)n * n), pbbuff((size_t)n * n);
  for (int c = 0; c < width; c++) {
    std::vector<int32_t> seqs;
    for (int i = 0; i < n; i++)
      if (rows[i][c] >= 0) seqs.push_back(i);
    for (size_t u = 0; u < seqs.size(); u++)
      for (size_t v = u + 1; v < seqs.size(); v++) {
        int x = seqs[u], y = seqs[v];
        int a = std::max(x, y), b = std::min(x, y);
        pabuff[(size_t)a * n + b].push_back(rows[a][c]);
        pbbuff[(size_t)a * n + b].push_back(rows[b][c]);
      }
  }
  for (int a = 1; a < n; a++) {
    for (int b = 0; b < a; b++) {
      const std::vector<int32_t> &pa = pabuff[(size_t)a * n + b];
      if (pa.empty()) { D[(size_t)a * n + b] = 0.99f; D[(size_t)b * n + a] = 0.99f; continue; }
      int32_t id = (int32_t)L.xa.size();
      L.xa.push_back(a);
      L.ya.push_back(b);
      L.off.push_back((int32_t)L.pa.size());
      L.cnt.push_back((int32_t)pa.size());
      L.nm.push_back((int32_t)pa.size());
      L.w.push_back(1.0f);
      L.pa.insert(L.pa.end(), pa.begin(), pa.end());
      L.pb.insert(L.pb.end(), pbbuff[(size_t)a * n + b].begin(),
                  pbbuff[(size_t)a * n + b].end());
      for (size_t k = 0; k < pa.size(); k++) L.pw.push_back(127);
      L.ent[a].push_back(id);
      L.ent[b].push_back(id);
      float d = 1.0f - (float)pa.size() / (float)(0.5 * (S.len[a] + S.len[b]));
      if (d < 0.0005f) d = 0.0005f;
      D[(size_t)a * n + b] = d;
      D[(size_t)b * n + a] = D[(size_t)a * n + b];
    }
  }
  for (int i = 0; i < n; i++) D[(size_t)i * n + i] = 0.0f;
  return 0;
}

// Order the library deterministically by (xa, ya). The parallel pair passes
// finish in arbitrary order, and the floating point accumulation of the
// consistency matrix depends on that order, so without this step two runs of
// the same input could differ slightly.
void sortLibrary(Library &L) {
  const size_t m = L.xa.size();
  std::vector<int32_t> ord(m);
  for (size_t i = 0; i < m; i++) ord[i] = (int32_t)i;
  std::sort(ord.begin(), ord.end(), [&](int32_t u, int32_t v) {
    if (L.xa[u] != L.xa[v]) return L.xa[u] < L.xa[v];
    return L.ya[u] < L.ya[v];
  });
  std::vector<int32_t> xa2, ya2, off2, cnt2, nm2;
  std::vector<float> w2;
  std::vector<int32_t> pa2, pb2;
  std::vector<int8_t> pw2;
  xa2.reserve(m); ya2.reserve(m); off2.reserve(m); cnt2.reserve(m);
  nm2.reserve(m); w2.reserve(m);
  size_t tot = 0;
  for (size_t t = 0; t < m; t++) tot += L.cnt[ord[t]];
  pa2.reserve(tot);
  pb2.reserve(tot);
  pw2.reserve(tot);
  std::vector<std::vector<int32_t> > ent2(L.n);
  for (size_t t = 0; t < m; t++) {
    int32_t e = ord[t];
    xa2.push_back(L.xa[e]);
    ya2.push_back(L.ya[e]);
    off2.push_back((int32_t)pa2.size());
    cnt2.push_back(L.cnt[e]);
    nm2.push_back(L.nm[e]);
    w2.push_back(L.w[e]);
    for (int k = 0; k < L.cnt[e]; k++) {
      pa2.push_back(L.pa[L.off[e] + k]);
      pb2.push_back(L.pb[L.off[e] + k]);
      pw2.push_back(L.pw[L.off[e] + k]);
    }
    ent2[L.xa[e]].push_back((int32_t)t);
    ent2[L.ya[e]].push_back((int32_t)t);
  }
  L.xa.swap(xa2); L.ya.swap(ya2); L.off.swap(off2); L.cnt.swap(cnt2);
  L.nm.swap(nm2); L.w.swap(w2); L.pa.swap(pa2); L.pb.swap(pb2);
  L.pw.swap(pw2); L.ent.swap(ent2);
}
