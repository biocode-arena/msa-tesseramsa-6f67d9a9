// TesseraMSA - posterior probabilities of pairwise residue pairing.
//
// The best-scoring pairwise alignment is a lossy summary: in regions of remote
// homology one path is chosen although many alternatives score almost as well.
// Here the ensemble of alignments of a pair is considered. Scores become
// weights w = 2^(score/temperature) using the same BLOSUM62 substitution model
// and affine gap penalties as the dynamic programme; end gaps are free, so an
// alignment may start and end in any cell. A forward/backward (sum over paths)
// pass then yields, for every residue pair, P(x_i aligned with y_j). Those
// probabilities weight the consistency term, the guide tree distances and the
// refinement objective, so unalignable regions contribute (nearly) nothing.
//
// Row-wise scaling: with row divisors tau_i the recursion for the scaled
// forward row is  R_i = delta_{i-1} + L_i(G_{i-1}), delta_i = delta_{i-1}/tau_i
// (and symmetrically backwards), which keeps every stored value in [0,1] while
// the logarithms of the scale factors carry the magnitude.
#include "common.h"



// emission weights between two position-specific distributions
static void emissions(const float *Ax, int p, const float *By, int q,
                      double temp, std::vector<double> &E) {
  std::vector<double> W((size_t)NA * NA);
  for (int a = 0; a < NA; a++)
    for (int b = 0; b < NA; b++)
      W[(size_t)a * NA + b] = std::pow(2.0, (double)BSi[a][b] / temp);
  // U[i][b] = sum_a Ax_i(a) W[a][b]
  std::vector<double> U((size_t)p * NA, 0.0);
  for (int i = 0; i < p; i++) {
    const float *ai = Ax + (size_t)i * NA;
    double *ui = &U[(size_t)i * NA];
    for (int a = 0; a < NA; a++) {
      if (ai[a] <= 0.0f) continue;
      const double *wa = &W[(size_t)a * NA];
      for (int b = 0; b < NA; b++) ui[b] += (double)ai[a] * wa[b];
    }
  }
  E.assign((size_t)p * q, 0.0);
  for (int i = 0; i < p; i++) {
    const double *ui = &U[(size_t)i * NA];
    double *ei = &E[(size_t)i * q];
    for (int j = 0; j < q; j++) {
      const float *bj = By + (size_t)j * NA;
      double acc = 0.0;
      for (int b = 0; b < NA; b++) acc += ui[b] * (double)bj[b];
      ei[j] = acc;
    }
  }
}

static void posteriorCore(const uint8_t *x, const float *Ax, int p,
                          const uint8_t *y, const float *By, int q,
                          double temp, double gapOpen, double gapExt,
                          double dom, PostResult &out) {
  std::vector<double> wm((size_t)NA * NA);
  for (int a = 0; a < NA; a++)
    for (int b = 0; b < NA; b++)
      wm[(size_t)a * NA + b] = std::pow(2.0, (double)BSi[a][b] / temp);
  std::vector<double> E;
  if (Ax && By) emissions(Ax, p, By, q, temp, E);
  const double wo = std::pow(2.0, -gapOpen / temp);
  const double we = std::pow(2.0, -gapExt / temp);
  const size_t Q1 = (size_t)q + 1;
  std::vector<double> F((size_t)(p + 1) * Q1, 0.0), Bv((size_t)(p + 1) * Q1, 0.0);
  std::vector<double> pm(q + 2, 0.0), px(q + 2, 0.0), py(q + 2, 0.0);
  std::vector<double> cm(q + 2, 0.0), cx(q + 2, 0.0), cy(q + 2, 0.0);
  std::vector<double> lsf(p + 2, 0.0), lsb(p + 3, 0.0);
  double delta = 1.0;  // exp(-lfs_{i-1})
  double logZ = -1e300;
  for (int i = 1; i <= p; i++) {
    const int ax = x ? x[i - 1] : 0;
    const double *wma = &wm[(size_t)ax * NA];
    double rowMax = 0.0;
    cm[0] = cx[0] = cy[0] = 0.0;
    for (int j = 1; j <= q; j++) {
      const double ew = (Ax && By) ? E[(size_t)(i - 1) * q + (j - 1)]
                                   : wma[y[j - 1]];
      const double m = ew * (delta + pm[j - 1] + px[j - 1] + py[j - 1]);
      const double xv = wo * cm[j - 1] + we * cx[j - 1];
      const double yv = wo * pm[j] + we * py[j];
      cm[j] = m;
      cx[j] = xv;
      cy[j] = yv;
      if (m > rowMax) rowMax = m;
      if (xv > rowMax) rowMax = xv;
      if (yv > rowMax) rowMax = yv;
    }
    if (!(rowMax > 0.0)) rowMax = 1e-300;
    const double inv = 1.0 / rowMax;
    double tot = 0.0;
    const size_t base = (size_t)i * Q1;
    for (int j = 1; j <= q; j++) {
      cm[j] *= inv;
      cx[j] *= inv;
      cy[j] *= inv;
      F[base + j] = cm[j];
      tot += cm[j] + cx[j] + cy[j];
    }
    lsf[i] = lsf[i - 1] + std::log(rowMax);
    delta *= inv;
    const double lv = std::log(tot > 0 ? tot : 1e-300) + lsf[i];
    if (lv > logZ) logZ = lv + std::log1p(std::exp(logZ - lv));
    else logZ = logZ + std::log1p(std::exp(lv - logZ));
    pm.swap(cm); px.swap(cx); py.swap(cy);
  }
  std::vector<double> bm(q + 2, 0.0), bx(q + 2, 0.0), by(q + 2, 0.0);
  std::vector<double> nm(q + 2, 0.0), nnx(q + 2, 0.0), nny(q + 2, 0.0);
  double eps = 1.0;  // exp(-lsb_{i+1}) : weight of "the alignment stops here"
  for (int i = p; i >= 1; i--) {
    double rowMax = 0.0;
    const double *wma = (i < p) ? &wm[(size_t)(x ? x[i] : 0) * NA] : NULL;
    for (int j = q; j >= 1; j--) {
      double w = 0.0;
      if (wma && j < q)
        w = (Ax && By) ? E[(size_t)i * q + j] : wma[y[j]];
      const double core = w * bm[j + 1];
      const double m = eps + core + wo * (nnx[j + 1] + by[j]);
      const double xv = eps + core + we * nnx[j + 1];
      const double yv = eps + core + we * by[j];
      nm[j] = m; nnx[j] = xv; nny[j] = yv;
      if (m > rowMax) rowMax = m;
      if (xv > rowMax) rowMax = xv;
      if (yv > rowMax) rowMax = yv;
    }
    if (!(rowMax > 0.0)) rowMax = 1.0;
    const double inv = 1.0 / rowMax;
    const size_t base = (size_t)i * Q1;
    for (int j = 1; j <= q; j++) {
      nm[j] *= inv; nnx[j] *= inv; nny[j] *= inv;
      Bv[base + j] = nm[j];
    }
    lsb[i] = lsb[i + 1] + std::log(rowMax);
    eps *= inv;
    bm.swap(nm); bx.swap(nnx); by.swap(nny);
    nm[q + 1] = 0.0; nnx[q + 1] = 0.0; nny[q + 1] = 0.0;
  }
  out.ia.clear();
  out.ib.clear();
  out.ip.clear();
  out.expPairs = 0.0;
  out.expMatch = 0.0;
  // One pass computes the expectations and the strongest alternative per row
  // and per column; a second pass reports the locally dominant pairs. Keeping
  // only pairs that are close to the best partner of both residues bounds the
  // library size (a residue can have a single true partner) and drops the
  // diffuse tail of the posterior, which is pure noise for consistency.
  std::vector<double> rmax(p + 1, 0.0), cmax(q + 1, 0.0), rk(p + 1, 0.0);
  for (int i = 1; i <= p; i++) {
    rk[i] = std::exp(lsf[i] + lsb[i] - logZ);
    const size_t base = (size_t)i * Q1;
    for (int j = 1; j <= q; j++) {
      double pp = F[base + j] * Bv[base + j] * rk[i];
      if (pp > 1.0) pp = 1.0;
      if (pp <= 0.0) continue;
      out.expPairs += pp;
      if (pp > rmax[i]) rmax[i] = pp;
      if (pp > cmax[j]) cmax[j] = pp;
      if (x && y && x[i - 1] == y[j - 1]) out.expMatch += pp;
    }
  }
  // Reporting rule: pairs with pp >= 0.02, but the library is capped at
  // 24 pairs per residue; when a pair of long, weakly related sequences would
  // exceed that, only the locally dominant alternatives are kept.
  const int cap = std::max(64, 24 * std::min(p, q));
  double alpha = dom;
  for (int pass = 0; pass < 4; pass++) {
    int cnt = 0;
    for (int i = 1; i <= p && cnt <= cap; i++) {
      const size_t base = (size_t)i * Q1;
      for (int j = 1; j <= q; j++) {
        double pp = F[base + j] * Bv[base + j] * rk[i];
        if (pp < 0.02) continue;
        if (alpha > 0.0 && (pp < alpha * rmax[i] || pp < alpha * cmax[j])) continue;
        cnt++;
      }
    }
    if (cnt <= cap) break;
    if (alpha <= 0.0) alpha = 0.25;
    else if (alpha < 0.5) alpha = 0.5;
    else if (alpha < 0.8) alpha = 0.8;
    else alpha = 1.0;
  }
  for (int i = 1; i <= p; i++) {
    const size_t base = (size_t)i * Q1;
    for (int j = 1; j <= q; j++) {
      double pp = F[base + j] * Bv[base + j] * rk[i];
      if (pp > 1.0) pp = 1.0;
      if (pp < 0.02) continue;
      if (alpha > 0.0 && (pp < alpha * rmax[i] || pp < alpha * cmax[j])) continue;
      out.ia.push_back(i - 1);
      out.ib.push_back(j - 1);
      out.ip.push_back((float)pp);
    }
  }
}

void pairPosterior(const uint8_t *x, int p, const uint8_t *y, int q,
                   double temp, double gapOpen, double gapExt, double dom,
                   PostResult &out) {
  posteriorCore(x, NULL, p, y, NULL, q, temp, gapOpen, gapExt, dom, out);
}

// Merge two posterior reports of the same pair (both are ordered by residue)
// into their average: an ensemble over two gap/score models, which is less
// sensitive to the calibration of either one alone.
static void mergePost(const PostResult &a, PostResult &b, PostResult &out) {
  out.ia.clear();
  out.ib.clear();
  out.ip.clear();
  size_t i = 0, j = 0;
  const size_t na = a.ia.size(), nb = b.ia.size();
  while (i < na || j < nb) {
    if (j >= nb || (i < na && (a.ia[i] < b.ia[j] ||
                               (a.ia[i] == b.ia[j] && a.ib[i] < b.ib[j])))) {
      out.ia.push_back(a.ia[i]);
      out.ib.push_back(a.ib[i]);
      out.ip.push_back(a.ip[i] * 0.5f);
      i++;
    } else if (i >= na || b.ia[j] > a.ia[i] || b.ib[j] > a.ib[i]) {
      out.ia.push_back(b.ia[j]);
      out.ib.push_back(b.ib[j]);
      out.ip.push_back(b.ip[j] * 0.5f);
      j++;
    } else {
      out.ia.push_back(a.ia[i]);
      out.ib.push_back(a.ib[i]);
      out.ip.push_back((a.ip[i] + b.ip[j]) * 0.5f);
      i++;
      j++;
    }
  }
  out.expPairs = 0.5 * (a.expPairs + b.expPairs);
  out.expMatch = 0.5 * (a.expMatch + b.expMatch);
}

// posterior probabilities between pinned profiles (each row normalised over NA)
void pairPosteriorProf(const float *Ax, int p, const float *By, int q,
                       double temp, double gapOpen, double gapExt, double dom,
                       PostResult &out) {
  posteriorCore(NULL, Ax, p, NULL, By, q, temp, gapOpen, gapExt, dom, out);
}

// posterior-derived distances and (optionally) the consistency library.
// `cand` lists the pairs to compute; when null, all pairs are used.
void posteriorLibrary(const Seqs &S, const Params &P, std::vector<float> &D,
                      Library *L, const std::vector<std::pair<int, int> > *cand) {
  const int n = S.n;
  D.assign((size_t)n * n, 0.0f);
  if (L) {
    L->clear();
    L->n = n;
    L->ent.assign(n, std::vector<int32_t>());
  }
  double deadline = P.t0 + 0.40 * P.budget;
  {
    double h = nowSec() + 0.5 * std::max(3.0, P.left());
    if (h < deadline) deadline = h;
  }
  const int npairs = cand ? (int)cand->size() : n * (n - 1) / 2;
#pragma omp parallel
  {
    PostResult pr;
#pragma omp for schedule(dynamic, 4)
    for (int k = 0; k < npairs; k++) {
      int a, b;
      if (cand) { a = (*cand)[k].first; b = (*cand)[k].second; }
      else {
        int c = 0;
        a = 1;
        while (c + a <= k) { c += a; a++; }
        b = k - c;
      }
      if (a == b) continue;
      if (nowSec() > deadline) continue;
      if ((int64_t)S.len[a] * S.len[b] > 6000000LL) {
        // too big for the forward/backward matrices: substitution ratio only
        int nm = 0, nc = 0;
        pairAlign(S, a, b, P, NULL, NULL, &nm, &nc);
        double norm = 0.5 * (double)(S.len[a] + S.len[b]);
        float d = (float)(1.0 - (double)nm / norm);
        if (d < 0.0005f) d = 0.0005f;
        D[(size_t)a * n + b] = d;
        D[(size_t)b * n + a] = d;
        continue;
      }
      if (P.ens > 0.0f) {
        PostResult q1, q2;
        pairPosterior(S.s[a].data(), S.len[a], S.s[b].data(), S.len[b], P.ftemp,
                      P.gopair, P.gepair, P.dom, q1);
        pairPosterior(S.s[a].data(), S.len[a], S.s[b].data(), S.len[b],
                      P.ftemp * (double)P.ensT, P.gopair * P.ens, P.gepair * P.ens,
                      P.dom, q2);
        mergePost(q1, q2, pr);
      } else {
        pairPosterior(S.s[a].data(), S.len[a], S.s[b].data(), S.len[b], P.ftemp,
                      P.gopair, P.gepair, P.dom, pr);
      }
      double norm = 0.5 * (double)(S.len[a] + S.len[b]);
      double ea = pr.expPairs / norm;
      if (ea > 1.0) ea = 1.0;
      float d = (float)(1.0 - ea);
      if (d < 0.0005f) d = 0.0005f;
      D[(size_t)a * n + b] = d;
      D[(size_t)b * n + a] = d;
      if (!L) continue;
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
        int32_t id = (int32_t)L->xa.size();
        int hi = std::max(a, b), lo = std::min(a, b);
        L->xa.push_back(hi);
        L->ya.push_back(lo);
        L->off.push_back((int32_t)L->pa.size());
        L->cnt.push_back((int32_t)Aidx.size());
        L->nm.push_back((int32_t)pr.expMatch);
        L->w.push_back((float)(sum / (double)Aidx.size()));
        const std::vector<int32_t> &ph = (hi == a) ? Aidx : Bidx;
        const std::vector<int32_t> &pl = (hi == a) ? Bidx : Aidx;
        L->pa.insert(L->pa.end(), ph.begin(), ph.end());
        L->pb.insert(L->pb.end(), pl.begin(), pl.end());
        L->pw.insert(L->pw.end(), W.begin(), W.end());
        L->ent[hi].push_back(id);
        L->ent[lo].push_back(id);
      }
    }
  }
  if (L) sortLibrary(*L);
}
