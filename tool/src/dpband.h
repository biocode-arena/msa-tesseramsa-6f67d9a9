// TesseraMSA - banded affine-gap DP with on-the-fly cell scores.
// Used when two very long profiles have to be merged: only a band around the
// proportional diagonal is evaluated and cell scores are produced by a
// provider object instead of a materialised matrix.
#pragma once
#include "common.h"

template <class Provider>
void affineDPBand(int p, int q, const Provider &prov,
                  const std::vector<float> &openA,
                  const std::vector<float> &openB, float ge, bool freeEnds,
                  int half, Path &path) {
  if (p <= 0 || q <= 0) {
    path.a.clear();
    path.b.clear();
    for (int i = 0; i < p; i++) { path.a.push_back(i); path.b.push_back(-1); }
    for (int j = 0; j < q; j++) { path.a.push_back(-1); path.b.push_back(j); }
    return;
  }
  // logical band [L[i], U[i]]; one extra cell of slack on each side is
  // computed so that the predecessors of every computed cell are defined.
  std::vector<int> lo(p + 1), hi(p + 1);
  const double sc = (double)q / (double)p;
  for (int i = 0; i <= p; i++) {
    double mid = (double)i * sc;
    int a = (int)(mid - half) - 2, b = (int)(mid + half) + 2;
    if (a < 0) a = 0;
    if (b > q) b = q;
    lo[i] = a;
    hi[i] = b;
  }
  const int tw = 2 * half + 16;
  std::vector<uint8_t> tb((size_t)(p + 1) * tw, 0);
  const size_t Q1 = (size_t)q + 1;
  std::vector<float> M(Q1, NEGINF), X(Q1, NEGINF), Y(Q1, NEGINF);
  std::vector<float> cM(Q1, NEGINF), cX(Q1, NEGINF), cY(Q1, NEGINF);
  std::vector<float> rowbuf(2 * half + 16, 0.0f);
  // row 0
  if (freeEnds) {
    for (int j = lo[0]; j <= hi[0]; j++) {
      X[j] = (j == 0) ? NEGINF : 0.0f;
      tb[j] = (uint8_t)((j == 1 ? 0 : 1) << 2);
    }
  } else {
    for (int j = lo[0]; j <= hi[0]; j++) {
      X[j] = (j == 1) ? openA[0] : X[j - 1] + (-ge);
      tb[j] = (uint8_t)((j == 1 ? 0 : 1) << 2);
    }
  }
  M[0] = 0.0f;
  float bestEnd = NEGINF;
  int bestI = 0, bestJ = 0;
  for (int i = 1; i <= p; i++) {
    // invalidate the strip of the previous row that this row may read
    for (int j = hi[i - 1] + 1; j <= hi[i]; j++) M[j] = X[j] = Y[j] = NEGINF;
    for (int j = lo[i] - 1; j >= 0 && j >= lo[i - 1] - 1; j--)
      if (j < lo[i - 1]) { M[j] = X[j] = Y[j] = NEGINF; }
    int jl = lo[i], jh = hi[i];
    if (jl < 1) jl = 1;
    cM[0] = cX[0] = cY[0] = NEGINF;
    if (jl == 1) {
      cY[0] = freeEnds ? 0.0f : (i == 1 ? M[0] + openB[0] : Y[0] + (-ge));
      tb[(size_t)i * tw] = (uint8_t)((i == 1 ? 0 : 2) << 4);
    }
    prov.row(i - 1, jl - 1, jh, rowbuf.data());
    const size_t tbase = (size_t)i * tw;
    const size_t pbase = (size_t)(i - 1) * tw;
    float ob = openB[i - 1];
    for (int j = jl; j <= jh; j++) {
      const int tj = j - lo[i];
      // M
      float bv = M[j - 1];
      int code = 0;
      if (X[j - 1] > bv) { bv = X[j - 1]; code = 1; }
      if (Y[j - 1] > bv) { bv = Y[j - 1]; code = 2; }
      if (freeEnds && bv < 0.0f) { bv = 0.0f; code = 3; }
      const float mv = bv + rowbuf[j - 1];
      // X: gap in A, consumes B column j-1
      float oa = openA[j - 1];
      float xv = cX[j - 1] + (-ge);
      int xcode = 1;
      float t = cM[j - 1] + oa;
      if (t > xv) { xv = t; xcode = 0; }
      t = cY[j - 1] + oa;
      if (t > xv) { xv = t; xcode = 2; }
      // Y: gap in B, consumes A column i-1
      float yv = Y[j] + (-ge);
      int ycode = 2;
      t = M[j] + ob;
      if (t > yv) { yv = t; ycode = 0; }
      t = X[j] + ob;
      if (t > yv) { yv = t; ycode = 1; }
      cM[j] = mv;
      cX[j] = xv;
      cY[j] = yv;
      tb[tbase + tj] = (uint8_t)(code | (xcode << 2) | (ycode << 4));
      if (mv > bestEnd) { bestEnd = mv; bestI = i; bestJ = j; }
    }
    for (int j = lo[i]; j <= hi[i]; j++) {
      M[j] = cM[j];
      X[j] = cX[j];
      Y[j] = cY[j];
      cM[j] = cX[j] = cY[j] = NEGINF;
    }
    (void)pbase;
  }
  int state = 0;
  if (!freeEnds) {
    bestI = p; bestJ = q;
    bestEnd = M[q];
    state = 0;
    if (X[q] > bestEnd) { bestEnd = X[q]; state = 1; }
    if (Y[q] > bestEnd) { bestEnd = Y[q]; state = 2; }
  }
  std::vector<int32_t> sa, sb;
  int i = bestI, j = bestJ;
  while (i > 0 && j > 0) {
    int tji = j - lo[i];
    if (tji < 0 || tji >= tw) break;
    uint8_t t = tb[(size_t)i * tw + tji];
    if (state == 0) {
      int code = t & 3;
      if (code == 3) { sa.push_back(i - 1); sb.push_back(j - 1); i--; j--; break; }
      sa.push_back(i - 1); sb.push_back(j - 1);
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
  }
  int ii = i, jj = j;
  while (ii > 0) { sa.push_back(ii - 1); sb.push_back(-1); ii--; }
  while (jj > 0) { sa.push_back(-1); sb.push_back(jj - 1); jj--; }
  std::reverse(sa.begin(), sa.end());
  std::reverse(sb.begin(), sb.end());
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
