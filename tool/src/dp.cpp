// TesseraMSA - profile construction and the affine-gap DP kernel
#include "common.h"
#include "dpband.h"

int64_t TES_CELL_CAP = 40000000LL;  // materialised cells before banding
#define CELL_CAP TES_CELL_CAP

float g_pc = 0.0f;
int g_pc_wt = 1;

void buildProfile(Group &g, const Seqs &S) {
  const int w = g.width, m = g.nseq();
  g.prof.assign((size_t)w * NA, 0.0f);
  g.occ.assign(w, 0.0f);
  g.gp.assign(w, 1.0f);
  if (w == 0 || m == 0) { g.totw = (float)m; return; }
  std::vector<float> cnt((size_t)w * NA, 0.0f);
  const bool useW = g_pc_wt != 0;
  float totw = 0.0f;
  for (int r = 0; r < m; r++) {
    const uint8_t *sq = S.s[g.mem[r]].data();
    const int32_t *row = g.rows[r].data();
    const float ww = useW ? S.w[g.mem[r]] : 1.0f;
    totw += ww;
    for (int c = 0; c < w; c++) {
      int32_t v = row[c];
      if (v >= 0) {
        cnt[(size_t)c * NA + sq[v]] += ww;
        g.occ[c] += ww;
      }
    }
  }
  if (totw <= 0.0f) totw = (float)m;
  g.totw = totw;
  const float invt = (float)m / totw;
  for (int c = 0; c < w; c++) {
    float o = g.occ[c];
    g.occ[c] = o * invt / (float)m;  // weighted occupancy in 0..1
    float *pf = &g.prof[(size_t)c * NA];
    const float *cc = &cnt[(size_t)c * NA];
    if (o <= 0.0f) {
      for (int a = 0; a < NA; a++) pf[a] = BG[a];
      g.gp[c] = 0.2f;
      continue;
    }
    float best = 0.0f;
    int nd = 0;
    float inv = 1.0f / o;
    for (int a = 0; a < NA; a++) {
      pf[a] = cc[a] * inv;
      if (cc[a] > best) best = cc[a];
      if (cc[a] > 0.0f) nd++;
    }
    // gap-open scale: conserved, well populated columns resist gaps
    float hom = best * inv;
    float scale = g.occ[c] * (0.5f + 0.5f * hom);
    if (nd <= 1) scale = std::max(scale, g.occ[c]);
    if (scale < 0.2f) scale = 0.2f;
    if (scale > 1.0f) scale = 1.0f;
    g.gp[c] = scale;
  }
}

void gapPropensity(const Group &g, const Seqs &S, std::vector<float> &p) {
  p = g.gp;
}

// traceback packing: bits 0-1 = M predecessor, bits 2-3 = X predecessor,
// bits 4-5 = Y predecessor.
//   M: 0=from M(i-1,j-1) 1=from X 2=from Y 3=start here
//   X: 0=from M(i,j-1)   1=from X 2=from Y      (gap in A, consumes B column)
//   Y: 0=from M(i-1,j)   1=from X 2=from Y      (gap in B, consumes A column)
// Banded variant: only cells with lo[i] <= j <= hi[i] are evaluated. Used to
// keep memory and time bounded when two very long profiles are merged.
static void bandLimits(int p, int q, int half, std::vector<int> &lo,
                       std::vector<int> &hi) {
  lo.assign(p + 1, 0);
  hi.assign(p + 1, 0);
  double sc = (q > 0 && p > 0) ? (double)q / (double)p : 1.0;
  for (int i = 0; i <= p; i++) {
    double mid = (double)i * sc;
    int a = (int)(mid - half), b = (int)(mid + half);
    if (a < 0) a = 0;
    if (b > q) b = q;
    lo[i] = a;
    hi[i] = b;
  }
}

void affineDP(int p, int q, const std::vector<float> &cell,
              const std::vector<float> &openA, const std::vector<float> &openB,
              float ge, bool freeEnds, Path &path, float *scoreOut) {
  const size_t Q1 = (size_t)q + 1;
  std::vector<float> M(Q1), X(Q1), Y(Q1), cM(Q1), cX(Q1), cY(Q1);
  std::vector<uint8_t> tb((size_t)(p + 1) * Q1, 0);
  const float g = -ge;  // gap extension is a penalty

  for (size_t j = 0; j < Q1; j++) { M[j] = X[j] = Y[j] = NEGINF; }
  M[0] = 0.0f;
  for (size_t j = 1; j < Q1; j++) {
    if (freeEnds) {
      X[j] = 0.0f;
    } else {
      X[j] = (j == 1) ? M[j - 1] + openA[0] : X[j - 1] + g;
    }
    tb[j] = (uint8_t)(((j == 1) ? 0 : 1) << 2);
  }
  float bestEnd = NEGINF;
  int bestI = 0, bestJ = 0, bestState = 0;
  for (int i = 1; i <= p; i++) {
    cM[0] = NEGINF;
    cX[0] = NEGINF;
    cY[0] = freeEnds ? 0.0f : (i == 1 ? M[0] + openB[0] : Y[0] + g);
    tb[(size_t)i * Q1] = (uint8_t)((i == 1 ? 0 : 2) << 4);
    const float *crow = &cell[(size_t)(i - 1) * q];
    float ob = openB[i - 1];
    for (int j = 1; j <= q; j++) {
      // M
      float bv = M[j - 1];
      int code = 0;
      if (X[j - 1] > bv) { bv = X[j - 1]; code = 1; }
      if (Y[j - 1] > bv) { bv = Y[j - 1]; code = 2; }
      if (freeEnds && bv < 0.0f) { bv = 0.0f; code = 3; }
      float mv = bv + crow[j - 1];
      // X: gap in A, consumes B column j-1
      float oa = openA[j - 1];
      float xv = cX[j - 1] + g;
      int xcode = 1;
      float t = cM[j - 1] + oa;
      if (t > xv) { xv = t; xcode = 0; }
      t = cY[j - 1] + oa;
      if (t > xv) { xv = t; xcode = 2; }
      // Y: gap in B, consumes A column i-1
      float yv = Y[j] + g;
      int ycode = 2;
      t = M[j] + ob;
      if (t > yv) { yv = t; ycode = 0; }
      t = X[j] + ob;
      if (t > yv) { yv = t; ycode = 1; }
      cM[j] = mv;
      cX[j] = xv;
      cY[j] = yv;
      tb[(size_t)i * Q1 + j] =
          (uint8_t)(code | (xcode << 2) | (ycode << 4));
      if (mv > bestEnd) { bestEnd = mv; bestI = i; bestJ = j; bestState = 0; }
    }
    M.swap(cM); X.swap(cX); Y.swap(cY);
  }
  if (!freeEnds) {
    bestEnd = M[q]; bestI = p; bestJ = q; bestState = 0;
    if (X[q] > bestEnd) { bestEnd = X[q]; bestState = 1; }
    if (Y[q] > bestEnd) { bestEnd = Y[q]; bestState = 2; }
  }
  if (scoreOut) *scoreOut = bestEnd;

  // traceback
  std::vector<int32_t> sa, sb;
  int i = bestI, j = bestJ, state = bestState;
  bool stop = false;
  while (!stop && (i > 0 || j > 0)) {
    if (i > 0 && j > 0) {
      uint8_t t = tb[(size_t)i * Q1 + j];
      if (state == 0) {
        int code = t & 3;
        sa.push_back(i - 1); sb.push_back(j - 1);
        if (code == 3) break;
        state = code;
        i--; j--;
      } else if (state == 1) {
        int code = (t >> 2) & 3;
        sa.push_back(-1); sb.push_back(j - 1);
        state = code;
        j--;
      } else {
        int code = (t >> 4) & 3;
        sa.push_back(i - 1); sb.push_back(-1);
        state = code;
        i--;
      }
    } else if (i > 0) {
      sa.push_back(i - 1); sb.push_back(-1);
      i--;
    } else {
      sa.push_back(-1); sb.push_back(j - 1);
      j--;
    }
  }
  std::reverse(sa.begin(), sa.end());
  std::reverse(sb.begin(), sb.end());
  // range actually covered by the core path
  int loA = p, loB = q, hiA = -1, hiB = -1;
  for (size_t k = 0; k < sa.size(); k++) {
    if (sa[k] >= 0) { if (sa[k] < loA) loA = sa[k]; if (sa[k] > hiA) hiA = sa[k]; }
    if (sb[k] >= 0) { if (sb[k] < loB) loB = sb[k]; if (sb[k] > hiB) hiB = sb[k]; }
  }
  path.a.clear(); path.b.clear();
  for (int k = 0; k < loA; k++) { path.a.push_back(k); path.b.push_back(-1); }
  for (int k = 0; k < loB; k++) { path.a.push_back(-1); path.b.push_back(k); }
  for (size_t k = 0; k < sa.size(); k++) {
    path.a.push_back(sa[k]); path.b.push_back(sb[k]);
  }
  for (int k = hiA + 1; k < p; k++) { path.a.push_back(k); path.b.push_back(-1); }
  for (int k = hiB + 1; k < q; k++) { path.a.push_back(-1); path.b.push_back(k); }
}

// ------------------------------------------------------------- profile-profile
void profileDP(const Group &A, const Group &B, const std::vector<float> *extra,
               const Params &P, Path &path) {
  const int p = A.width, q = B.width;
  if (p == 0 || q == 0) {
    path.a.clear(); path.b.clear();
    for (int i = 0; i < p; i++) { path.a.push_back(i); path.b.push_back(-1); }
    for (int j = 0; j < q; j++) { path.a.push_back(-1); path.b.push_back(j); }
    return;
  }
  // u_i[b] = sum_a fA_i(a) * BS[a][b]
  std::vector<float> u((size_t)p * NA, 0.0f);
  for (int i = 0; i < p; i++) {
    const float *fi = &A.prof[(size_t)i * NA];
    float *ui = &u[(size_t)i * NA];
    for (int a = 0; a < NA; a++) {
      float fa = fi[a];
      if (fa == 0.0f) continue;
      const float *ba = BSf[a];
      for (int b = 0; b < NA; b++) ui[b] += fa * ba[b];
    }
  }
  std::vector<float> cell;
  const bool small = (int64_t)p * q <= CELL_CAP;
  if (small) {
    cell.assign((size_t)p * q, 0.0f);
    for (int i = 0; i < p; i++) {
      const float *ui = &u[(size_t)i * NA];
      float *ci = &cell[(size_t)i * q];
      const float *bprof = B.prof.data();
      for (int j = 0; j < q; j++) {
        const float *fj = bprof + (size_t)j * NA;
        float acc = 0.0f;
        for (int b = 0; b < NA; b++) acc += ui[b] * fj[b];
        ci[j] = acc;
      }
    }
  }
  if (small && (P.bw != 1.0f || P.pmode != 0)) {
    const float bw = P.bw;
    if (P.pmode == 0) {
      for (size_t k = 0; k < cell.size(); k++) cell[k] *= bw;
    } else {
      for (int i = 0; i < p; i++) {
        float oi = A.occ[i];
        float *ci = &cell[(size_t)i * q];
        for (int j = 0; j < q; j++) ci[j] *= bw * oi * B.occ[j];
      }
    }
  }
  if (small && extra) {
    for (size_t k = 0; k < cell.size(); k++) cell[k] += (*extra)[k];
  }
  std::vector<float> openA(q), openB(p);
  const float gm = P.gamma;
  for (int j = 0; j < q; j++) {
    float t = (P.gmode == 0) ? 1.0f : (P.gmode == 1 ? B.occ[j] : (B.gp.empty() ? 1.0f : B.gp[j]));
    openA[j] = -P.go * (1.0f + gm * (t - 1.0f));
  }
  for (int i = 0; i < p; i++) {
    float t = (P.gmode == 0) ? 1.0f : (P.gmode == 1 ? A.occ[i] : (A.gp.empty() ? 1.0f : A.gp[i]));
    openB[i] = -P.go * (1.0f + gm * (t - 1.0f));
  }
  if (small) {
    affineDP(p, q, cell, openA, openB, P.ge, P.freeEnds != 0, path, NULL);
    return;
  }
  struct Prov {
    const float *u;
    const float *bp;
    const float *ex;
    int q;
    float bw;
    void row(int i, int j0, int j1, float *dst) const {
      const float *ui = u + (size_t)i * NA;
      for (int j = j0; j < j1; j++) {
        const float *fj = bp + (size_t)j * NA;
        float acc = 0.0f;
        for (int b = 0; b < NA; b++) acc += ui[b] * fj[b];
        dst[j - j0] = acc * bw;
      }
    }
  };
  Prov pr{u.data(), B.prof.data(), NULL, q, P.bw};
  int half = (int)(CELL_CAP / (double)std::max(1, std::max(p, q)));
  int floor = std::min(std::min(p, q) / 2 + 8, 4000);
  if (half < floor) half = floor;
  if (half < 128) half = 128;
  affineDPBand(p, q, pr, openA, openB, P.ge, P.freeEnds != 0, half, path);
}

