// TesseraMSA - second consistency pass: pairwise information re-estimated with
// pinned profiles taken from the current alignment.
//
// A single sequence-sequence alignment of two 22% identical proteins is noisy.
// Once a first multiple alignment exists, each sequence can be represented by
// the profile of the columns it sits in (leave-one-out so a sequence never
// reinforces itself). Aligning those representations with the pair HMM
// posterior machinery yields a consistency library with far fewer spurious
// residue pairs, and the alignment is then rebuilt from scratch with it.
#include "common.h"

void pairPosteriorProf(const float *Ax, int p, const float *By, int q,
                       double temp, double gapOpen, double gapExt,
                       PostResult &out);

void colStats(const Seqs &S, const std::vector<std::vector<int32_t> > &rows,
              int width, ColStats &cs) {
  const int n = S.n;
  cs.width = width;
  cs.cnt.assign((size_t)width * NA, 0);
  cs.nres.assign(width, 0);
  cs.off.assign(n + 1, 0);
  for (int i = 0; i < n; i++) cs.off[i + 1] = cs.off[i] + S.len[i];
  cs.col.assign(cs.off[n], -1);
  for (int i = 0; i < n; i++) {
    const uint8_t *sq = S.s[i].data();
    const int32_t *r = rows[i].data();
    int32_t *cp = &cs.col[cs.off[i]];
    for (int c = 0; c < width; c++) {
      int32_t v = r[c];
      if (v >= 0) {
        cs.cnt[(size_t)c * NA + sq[v]]++;
        cs.nres[c]++;
        cp[v] = c;
      }
    }
  }
}

// Pinned distribution for the residues of x: the distribution of the column
// each residue sits in, computed with x and (if given) its comparison partner
// removed so that a pair never reinforces itself.
static void pinOne(const Seqs &S, const Params &P, const ColStats &cs,
                   const std::vector<std::vector<int32_t> > &rows, int x,
                   int excl, std::vector<float> &pin) {
  const int p = S.len[x];
  pin.assign((size_t)p * NA, 0.0f);
  const uint8_t *sq = S.s[x].data();
  const int32_t *cx = &cs.col[cs.off[x]];
  const uint8_t *eq = excl >= 0 ? S.s[excl].data() : NULL;
  const int32_t *er = excl >= 0 ? rows[excl].data() : NULL;
  const float psm = P.psm;
  for (int v = 0; v < p; v++) {
    int c = cx[v];
    float *dst = &pin[(size_t)v * NA];
    const int xl = sq[v];
    if (c < 0) { dst[xl] = 1.0f; continue; }
    const int32_t *cc = &cs.cnt[(size_t)c * NA];
    int el = -1;
    int ev = er ? er[c] : -1;
    if (ev >= 0) el = eq[ev];
    int m = cs.nres[c] - 1 - (ev >= 0 ? 1 : 0);
    if (m <= 0) { dst[xl] = 1.0f; continue; }
    float tot = 0.0f;
    for (int a = 0; a < NA; a++) {
      float f = (float)(cc[a] - (a == xl ? 1 : 0) - (a == el ? 1 : 0)) +
                psm * BG[a];
      if (f < 0.0f) f = 0.0f;
      dst[a] = f;
      tot += f;
    }
    if (tot <= 0.0f) {
      for (int a = 0; a < NA; a++) dst[a] = BG[a];
      continue;
    }
    float inv = 1.0f / tot;
    for (int a = 0; a < NA; a++) dst[a] *= inv;
  }
}

void pinnedLibrary(const Seqs &S, const Params &P, const ColStats &cs,
                   const std::vector<std::vector<int32_t> > &rows,
                   const std::vector<std::pair<int, int> > &pairs,
                   const std::vector<float> &Din, std::vector<float> &D,
                   Library &L) {
  const int n = S.n;
  D = Din;
  L.clear();
  L.n = n;
  L.ent.assign(n, std::vector<int32_t>());
  double deadline = nowSec() + 0.45 * std::max(5.0, P.left());
  const double hard = P.t0 + 0.86 * P.budget;
  if (deadline > hard) deadline = hard;
#pragma omp parallel
  {
    PostResult pr, q1, q2;
    std::vector<float> px, py;
#pragma omp for schedule(dynamic, 2)
    for (size_t k = 0; k < pairs.size(); k++) {
      int a = pairs[k].first, b = pairs[k].second;
      if (nowSec() > deadline) continue;
      pinOne(S, P, cs, rows, a, b, px);
      pinOne(S, P, cs, rows, b, a, py);
      pairPosteriorProf(px.data(), S.len[a], py.data(), S.len[b], P.ftemp,
                        P.gopair, P.gepair, P.dom, pr);
      double norm = 0.5 * (double)(S.len[a] + S.len[b]);
      double ea = pr.expPairs / norm;
      if (ea > 1.0) ea = 1.0;
      float d = (float)(1.0 - ea);
      if (d < 0.0005f) d = 0.0005f;
      D[(size_t)a * n + b] = d;
      D[(size_t)b * n + a] = d;
      std::vector<int32_t> Aidx, Bidx;
      std::vector<int8_t> W;
      double sum = 0.0;
      for (size_t t = 0; t < pr.ip.size(); t++) {
        if (pr.ip[t] < P.ppmin) continue;
        Aidx.push_back(pr.ia[t]);
        Bidx.push_back(pr.ib[t]);
        double pv = (double)pr.ip[t];
        if (P.sharp != 1.0) pv = std::pow(pv, (double)P.sharp);
        double wv = 127.0 * pv;
        if (wv > 127.0) wv = 127.0;
        W.push_back((int8_t)wv);
        sum += pr.ip[t];
      }
      if (Aidx.empty()) continue;
#pragma omp critical
      {
        int32_t id = (int32_t)L.xa.size();
        int hi = std::max(a, b), lo = std::min(a, b);
        L.xa.push_back(hi);
        L.ya.push_back(lo);
        L.off.push_back((int32_t)L.pa.size());
        L.cnt.push_back((int32_t)Aidx.size());
        L.nm.push_back((int32_t)pr.expMatch);
        L.w.push_back((float)(sum / (double)Aidx.size()));
        const std::vector<int32_t> &ph = (hi == a) ? Aidx : Bidx;
        const std::vector<int32_t> &pl = (hi == a) ? Bidx : Aidx;
        L.pa.insert(L.pa.end(), ph.begin(), ph.end());
        L.pb.insert(L.pb.end(), pl.begin(), pl.end());
        L.pw.insert(L.pw.end(), W.begin(), W.end());
        L.ent[hi].push_back(id);
        L.ent[lo].push_back(id);
      }
    }
  }
  sortLibrary(L);
}
