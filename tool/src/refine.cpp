// TesseraMSA - iterative refinement against the consistency objective
#include "common.h"
#include <random>

struct Refiner {
  const Seqs &S;
  const Params &P;
  const Library &L;
  std::vector<std::vector<int32_t> > &rows;
  int &width;
  int n, cap;
  std::vector<int32_t> off, inv;  // residue -> column
  std::vector<int32_t> cnt;       // cap*NA residue counts per column
  std::vector<int32_t> nres;      // residues per column
  std::vector<float> tab;         // NA*cap table: mean BS[a][profile column]
  std::vector<float> gpt;         // cap gap-open scale factors
  std::vector<int32_t> mark;
  std::vector<int32_t> posOf;     // batch column id -> current column position
  uint64_t gen = 0;
  double fsa = 0.0;
  std::mt19937 rng;

  Refiner(const Seqs &S_, const Params &P_, const Library &L_,
          std::vector<std::vector<int32_t> > &rows_, int &width_)
      : S(S_), P(P_), L(L_), rows(rows_), width(width_), n(S_.n) {
    cap = width_;
    off.assign(n + 1, 0);
    for (int i = 0; i < n; i++) off[i + 1] = off[i] + S.len[i];
    inv.assign(off[n], -1);
    mark.assign(L.numEntries() + 1, -1);
    rng.seed(20240617);
    rebuildCounts();
    rebuildMaps();
    fsa = totalFSA();
  }

  void rebuildMaps() {
    std::fill(inv.begin(), inv.end(), -1);
    for (int i = 0; i < n; i++) {
      const int32_t *r = rows[i].data();
      int32_t *b = &inv[off[i]];
      for (int c = 0; c < width; c++) {
        int32_t v = r[c];
        if (v >= 0) b[v] = c;
      }
    }
  }

  void rebuildCounts() {
    cnt.assign((size_t)cap * NA, 0);
    nres.assign(cap, 0);
    for (int i = 0; i < n; i++) {
      const uint8_t *sq = S.s[i].data();
      int32_t *r = rows[i].data();
      for (int c = width; c < cap; c++) r[c] = -1;
      for (int c = 0; c < width; c++) {
        int32_t v = r[c];
        if (v >= 0) { cnt[(size_t)c * NA + sq[v]]++; nres[c]++; }
      }
    }
  }

  void buildTab() {
    tab.assign((size_t)NA * cap, 0.0f);
    gpt.assign(cap, 1.0f);
    for (int j = 0; j < width; j++) {
      int m = nres[j];
      if (m <= 0) { gpt[j] = 0.2f; continue; }
      {
        int best = 0, nd = 0;
        const int32_t *cj0 = &cnt[(size_t)j * NA];
        for (int a = 0; a < NA; a++) {
          if (cj0[a] > best) best = cj0[a];
          if (cj0[a] > 0) nd++;
        }
        float occ = (float)m / (float)n;
        float hom = (float)best / (float)m;
        float sc = (P.gmode == 0) ? 1.0f : (P.gmode == 1 ? occ : occ * (0.5f + 0.5f * hom));
        if (nd <= 1 && P.gmode == 2) sc = std::max(sc, occ);
        if (sc < 0.2f) sc = 0.2f;
        if (sc > 1.0f) sc = 1.0f;
        gpt[j] = sc;
      }
      float inv_m = 1.0f / (float)m;
      const int32_t *cj = &cnt[(size_t)j * NA];
      for (int a = 0; a < NA; a++) {
        const int *ba = BSi[a];
        float acc = 0.0f;
        for (int b = 0; b < NA; b++) acc += (float)ba[b] * (float)cj[b];
        tab[(size_t)a * cap + j] = acc * inv_m;
      }
    }
  }

  double entryScore(int32_t e) const {
    int a = L.xa[e], b = L.ya[e];
    const int32_t *ia = &inv[off[a]], *ib = &inv[off[b]];
    const int32_t *pa = &L.pa[L.off[e]], *pb = &L.pb[L.off[e]];
    const int8_t *pw = &L.pw[L.off[e]];
    int cn = L.cnt[e];
    double s = 0.0;
    const double oe = P.objexp;
    for (int k = 0; k < cn; k++) {
      int32_t ca = ia[pa[k]];
      if (ca >= 0 && ca == ib[pb[k]]) {
        double w = (double)pw[k] * (1.0 / 127.0);
        s += (oe == 1.0) ? w : std::pow(w, oe);
      }
    }
    return s * L.w[e];
  }

  double totalFSA() const {
    double s = 0.0;
    for (size_t e = 0; e < L.xa.size(); e++) s += entryScore((int32_t)e);
    return s;
  }

  void growCap(int need) {
    if (need <= cap) return;
    int newcap = std::max(need, cap + cap / 2 + 128);
    for (int i = 0; i < n; i++) rows[i].resize(newcap, -1);
    cnt.resize((size_t)newcap * NA, 0);
    nres.resize(newcap, 0);
    tab.resize((size_t)newcap * NA, 0.0f);
    cap = newcap;
  }

  // -------------------------------------------------- sequence vs profile move
  struct Proposal {
    int x = -1;
    std::vector<int32_t> pa, pb;  // the alignment path (residue, column id)
    double newScore = 0.0;
  };

  void proposeSeq(int x, Proposal &pr, const Params *Pv = NULL) {
    const Params &P = Pv ? *Pv : this->P;
    const int p = S.len[x], q = width;
    pr.x = x;
    pr.newScore = 0.0;
    if ((int64_t)p * (int64_t)q > 60000000LL) return;  // keep memory bounded
    pr.pa.clear();
    pr.pb.clear();
    if (p == 0 || q == 0) return;
    const int32_t *rowx = rows[x].data();
    std::vector<float> extra;
    float totW = 0.0f;
    if (P.lam > 0.0f && !L.ent[x].empty()) {
      extra.assign((size_t)p * q, 0.0f);
      for (size_t t = 0; t < L.ent[x].size(); t++) {
        int32_t e = L.ent[x][t];
        bool xHi = (L.xa[e] == x);
        int other = xHi ? L.ya[e] : L.xa[e];
        const int32_t *io = &inv[off[other]];
        const int32_t *px = xHi ? &L.pa[L.off[e]] : &L.pb[L.off[e]];
        const int32_t *py = xHi ? &L.pb[L.off[e]] : &L.pa[L.off[e]];
        const int8_t *pw = &L.pw[L.off[e]];
        int cn = L.cnt[e];
        float ww = L.w[e];
        totW += ww;
        for (int k = 0; k < cn; k++) {
          int32_t i = px[k], j = io[py[k]];
          if (i < 0 || j < 0) continue;
          extra[(size_t)i * q + j] += ww * (float)pw[k] * (1.0f/127.0f);
        }
      }
    }
    std::vector<float> cell((size_t)p * q);
    const float bweight = P.bw;
    for (int i = 0; i < p; i++) {
      const float *trow = &tab[(size_t)S.s[x][i] * cap];
      float *ci = &cell[(size_t)i * q];
      if (bweight == 1.0f) memcpy(ci, trow, sizeof(float) * q);
      else for (int j = 0; j < q; j++) ci[j] = bweight * trow[j];
    }
    // exclude x itself from the columns it occupies
    {
      std::vector<float> fix((size_t)NA * NA);
      for (int c = 0; c < q; c++) {
        int32_t v = rowx[c];
        if (v < 0) continue;
        int m = nres[c];
        if (m <= 1) {
          for (int i = 0; i < p; i++) cell[(size_t)i * q + c] = 0.0f;
          continue;
        }
        int xl = S.s[x][v];
        float invm1 = 1.0f / (float)(m - 1);
        const int32_t *cj = &cnt[(size_t)c * NA];
        for (int a = 0; a < NA; a++) {
          const int *ba = BSi[a];
          float acc = 0.0f;
          for (int b = 0; b < NA; b++) {
            float cb = (float)(cj[b] - (b == xl ? 1 : 0));
            if (cb > 0.0f) acc += (float)ba[b] * cb;
          }
          fix[a] = acc * invm1;
        }
        for (int i = 0; i < p; i++) cell[(size_t)i * q + c] = fix[S.s[x][i]];
      }
    }
    if (totW > 0.0f) {
      const float lam = P.lam, kappa = P.kap;
      // (lam applied below, same scale as in the progressive merges)
      float invn = 1.0f / (float)(n > 1 ? n - 1 : 1);
      for (int j = 0; j < q; j++) {
        float den = totW * ((float)nres[j] * invn) + kappa;
        for (int i = 0; i < p; i++) {
          size_t idx = (size_t)i * q + j;
          float k = extra[idx];
          if (k <= 0.0f) continue;
          float add = lam * k / den;
          if (add > lam) add = lam;
          cell[idx] += add;
        }
      }
    }
    std::vector<float> openA(q), openB(p);
    const float gm = P.gamma;
    for (int j = 0; j < q; j++)
      openA[j] = -P.go * (1.0f + gm * (gpt[j] - 1.0f));
    float ob = -P.go;
    for (int i = 0; i < p; i++) openB[i] = ob;
    Path path;
    affineDP(p, q, cell, openA, openB, P.ge, P.freeEnds != 0, path, NULL);
    pr.pa = path.a;
    pr.pb = path.b;
    if (getenv("TES_CHECK")) {
      std::vector<int32_t> seenA(p, 0), seenB(q, 0);
      for (size_t t = 0; t < pr.pa.size(); t++) {
        if (pr.pa[t] >= 0) seenA[pr.pa[t]]++;
        if (pr.pb[t] >= 0) seenB[pr.pb[t]]++;
      }
      for (int i = 0; i < p; i++)
        if (seenA[i] != 1) { fprintf(stderr, "PATH BUG seq %d residue %d count %d (p=%d q=%d)\n", x, i, seenA[i], p, q); break; }
      for (int j = 0; j < q; j++)
        if (seenB[j] != 1) { fprintf(stderr, "PATH BUG seq %d column %d count %d\n", x, j, seenB[j]); break; }
      // monotone check
      int last = -1;
      for (size_t t = 0; t < pr.pa.size(); t++)
        if (pr.pa[t] >= 0) { if (pr.pa[t] <= last) fprintf(stderr,"PATH ORDER BUG seq %d\n", x); last = pr.pa[t]; }
    }
    // score of the proposal (column ids of the snapshot)
    double s = 0.0;
    std::vector<int32_t> newcol(p, -2);
    for (size_t t = 0; t < pr.pa.size(); t++)
      if (pr.pa[t] >= 0 && pr.pb[t] >= 0) newcol[pr.pa[t]] = pr.pb[t];
    for (size_t t = 0; t < L.ent[x].size(); t++) {
      int32_t e = L.ent[x][t];
      bool xHi = (L.xa[e] == x);
      int other = xHi ? L.ya[e] : L.xa[e];
      const int32_t *io = &inv[off[other]];
      const int32_t *px = xHi ? &L.pa[L.off[e]] : &L.pb[L.off[e]];
      const int32_t *py = xHi ? &L.pb[L.off[e]] : &L.pa[L.off[e]];
      const int8_t *pw = &L.pw[L.off[e]];
      int cn = L.cnt[e];
      float ww = L.w[e];
      const double oe = P.objexp;
      for (int k = 0; k < cn; k++) {
        int32_t c = newcol[px[k]];
        if (c >= 0 && c == io[py[k]]) {
          double w = (double)pw[k] * (1.0 / 127.0);
          s += ww * ((oe == 1.0) ? w : std::pow(w, oe));
        }
      }
    }
    pr.newScore = s;
  }

  double seqEntryScore(int x) const {
    double s = 0.0;
    for (size_t t = 0; t < L.ent[x].size(); t++) s += entryScore(L.ent[x][t]);
    return s;
  }

  // Apply a whole batch of accepted sequence moves in one layout rebuild.
  // All paths refer to the snapshot column numbering taken at batch start,
  // and a sequence move only ever inserts new columns, so the union of the
  // insertions is well defined.
  void applyBatch(std::vector<Proposal> &acc) {
    const int W0 = width;
    std::vector<std::vector<int32_t> > oldrows(n);
    for (int i = 0; i < n; i++)
      oldrows[i].assign(rows[i].begin(), rows[i].begin() + W0);
    // fresh columns anchored after snapshot column c (-1 = before the first)
    std::vector<std::vector<std::pair<int, int> > > fresh(W0 + 1);
    std::vector<std::vector<int32_t> > resAtSnap(acc.size());
    std::vector<int> movedSeq(n, -1);
    for (size_t m = 0; m < acc.size(); m++) {
      const Proposal &pr = acc[m];
      movedSeq[pr.x] = (int)m;
      resAtSnap[m].assign(W0, -1);
      int anchor = -1;
      for (size_t t = 0; t < pr.pa.size(); t++) {
        if (pr.pb[t] >= 0) {
          anchor = pr.pb[t];
          if (pr.pa[t] >= 0) resAtSnap[m][pr.pb[t]] = pr.pa[t];
        } else if (pr.pa[t] >= 0) {
          fresh[anchor + 1].push_back(std::make_pair((int)m, pr.pa[t]));
        }
      }
    }
    std::vector<int32_t> snapAt, freshOwn, freshRes;
    for (int c = 0; c <= W0; c++) {
      if (c > 0) { snapAt.push_back(c - 1); freshOwn.push_back(-1); freshRes.push_back(-1); }
      for (size_t u = 0; u < fresh[c].size(); u++) {
        snapAt.push_back(-1);
        freshOwn.push_back(fresh[c][u].first);
        freshRes.push_back(fresh[c][u].second);
      }
    }
    const int newW = (int)snapAt.size();
    growCap(newW);
#pragma omp parallel for schedule(dynamic, 4)
    for (int i = 0; i < n; i++) {
      int32_t *dst = rows[i].data();
      int m = movedSeq[i];
      for (int t = 0; t < newW; t++) {
        int32_t c = snapAt[t];
        int32_t v;
        if (c >= 0) v = (m >= 0) ? resAtSnap[m][c] : oldrows[i][c];
        else v = (freshOwn[t] == m && m >= 0) ? freshRes[t] : -1;
        dst[t] = v;
      }
      for (int t = newW; t < cap; t++) dst[t] = -1;
    }
    width = newW;
  }

  // ------------------------------------------------ residue projection move
  // Place every residue of x into an existing column (order preserving, at
  // most one residue of x per column) so that the weight of the library pairs
  // it reproduces is maximised. This is an exact optimisation of the
  // consistency objective on the fixed column skeleton, so it repairs the
  // single-residue gap shifts that the scoring-based moves leave behind.
  struct ProjProposal {
    int x = -1;
    std::vector<int32_t> col;  // per residue: column id or -1
    double newScore = 0.0;
  };

  void projectSeq(int x, ProjProposal &pr) {
    const int p = S.len[x], q = width;
    pr.x = x;
    pr.col.assign(p, -1);
    pr.newScore = 0.0;
    if (p == 0 || q < p) return;
    if ((int64_t)p * q > 60000000LL) return;  // memory guard
    // K[i][j] = weight of library pairs that place residue i in column j
    std::vector<float> K((size_t)p * q, 0.0f);
    for (size_t t = 0; t < L.ent[x].size(); t++) {
      int32_t e = L.ent[x][t];
      bool xHi = (L.xa[e] == x);
      int other = xHi ? L.ya[e] : L.xa[e];
      const int32_t *io = &inv[off[other]];
      const int32_t *px = xHi ? &L.pa[L.off[e]] : &L.pb[L.off[e]];
      const int32_t *py = xHi ? &L.pb[L.off[e]] : &L.pa[L.off[e]];
      const int8_t *pw = &L.pw[L.off[e]];
      int cn = L.cnt[e];
      float ww = L.w[e] * (1.0f / 127.0f);
      for (int k = 0; k < cn; k++) {
        int32_t i = px[k], j = io[py[k]];
        if (i < 0 || j < 0 || j >= q) continue;
        K[(size_t)i * q + j] += ww * (float)pw[k];
      }
    }
    // monotone injection DP with affine-free transitions
    // dp[i][j] = best mass for residues 0..i inside columns 0..j-1
    std::vector<float> cur(q + 1, NEGINF), prev(q + 1, NEGINF);
    std::vector<uint8_t> tb((size_t)p * (q + 1), 0);
    for (int i = 0; i < p; i++) {
      float *ki = &K[(size_t)i * q];
      cur[0] = NEGINF;
      const float pmu = P.pmu;
      for (int j = 1; j <= q; j++) {
        if (pmu > 0.0f) ki[j - 1] -= pmu * (float)nres[j - 1] / (float)n;
        float before = (i == 0) ? 0.0f : prev[j - 1];
        float take = (before <= NEGINF * 0.5f) ? NEGINF : before + ki[j - 1];
        float skip = (i == 0) ? NEGINF : cur[j - 1];
        if (take >= skip) {
          cur[j] = take;
          tb[(size_t)i * (q + 1) + j] = 1;
        } else {
          cur[j] = skip;
          tb[(size_t)i * (q + 1) + j] = 0;
        }
      }
      prev.swap(cur);
    }
    // traceback
    int j = q;
    for (int i = p - 1; i >= 0; i--) {
      while (j > 0 && !tb[(size_t)i * (q + 1) + j]) j--;
      if (j <= 0) { pr.col.assign(p, -1); return; }
      pr.col[i] = j - 1;
      j--;
    }
    double s = 0.0;
    for (size_t t = 0; t < L.ent[x].size(); t++) {
      int32_t e = L.ent[x][t];
      bool xHi = (L.xa[e] == x);
      int other = xHi ? L.ya[e] : L.xa[e];
      const int32_t *io = &inv[off[other]];
      const int32_t *px = xHi ? &L.pa[L.off[e]] : &L.pb[L.off[e]];
      const int32_t *py = xHi ? &L.pb[L.off[e]] : &L.pa[L.off[e]];
      const int8_t *pw = &L.pw[L.off[e]];
      int cn = L.cnt[e];
      float ww = L.w[e] * (1.0f / 127.0f);
      for (int k = 0; k < cn; k++) {
        int32_t c = pr.col[px[k]];
        if (c >= 0 && c == io[py[k]]) s += (double)ww * (double)pw[k];
      }
    }
    pr.newScore = s;
  }

  // Rewrite the rows of a batch of projected sequences in place: no new
  // columns are created, only existing ones are re-used.
  bool applyProj(const ProjProposal &pr) {
    const int x = pr.x;
    if (pr.col.empty()) return false;
    double oldScore = seqEntryScore(x);
    if (pr.newScore <= oldScore + 1e-9) return false;
    int32_t *r = rows[x].data();
    for (int c = 0; c < width; c++) r[c] = -1;
    for (size_t i = 0; i < pr.col.size(); i++)
      if (pr.col[i] >= 0) r[pr.col[i]] = (int32_t)i;
    int32_t *ib = &inv[off[x]];
    for (size_t i = 0; i < pr.col.size(); i++) ib[i] = pr.col[i];
    fsa += pr.newScore - oldScore;
    return true;
  }

  // ------------------------------------------------------- subtree split move
  bool subMove(int node, const std::vector<int32_t> &left,
               const std::vector<int32_t> &right) {
    const int nleaves = n;
    std::vector<int32_t> s1;
    {
      std::vector<int32_t> stk(1, node);
      while (!stk.empty()) {
        int v = stk.back();
        stk.pop_back();
        if (v < nleaves) s1.push_back(v);
        else {
          stk.push_back(left[v - nleaves]);
          stk.push_back(right[v - nleaves]);
        }
      }
    }
    if ((int)s1.size() >= n || s1.empty()) return false;
    std::vector<int32_t> idxA(n, -1), idxB(n, -1);
    std::vector<int32_t> s2;
    for (size_t t = 0; t < s1.size(); t++) idxA[s1[t]] = (int32_t)t;
    for (int i = 0; i < n; i++)
      if (idxA[i] < 0) { idxB[i] = (int32_t)s2.size(); s2.push_back(i); }
    std::vector<int32_t> cross;
    for (size_t t = 0; t < s1.size(); t++) {
      int x = s1[t];
      for (size_t u = 0; u < L.ent[x].size(); u++) {
        int32_t e = L.ent[x][u];
        int other = (L.xa[e] == x) ? L.ya[e] : L.xa[e];
        if (idxA[other] >= 0) continue;
        if (mark[e] == (int32_t)gen) continue;
        mark[e] = (int32_t)gen;
        cross.push_back(e);
      }
    }
    gen++;
    if (cross.empty()) return false;
    double oldScore = 0.0;
    for (size_t t = 0; t < cross.size(); t++) oldScore += entryScore(cross[t]);
    Group A, B;
    A.mem = s1;
    B.mem = s2;
    std::vector<int32_t> colA(width, -1), colB(width, -1);
    int wa = 0, wb = 0;
    for (int c = 0; c < width; c++) {
      for (size_t t = 0; t < s1.size(); t++)
        if (rows[s1[t]][c] >= 0) { colA[c] = wa++; break; }
      for (size_t t = 0; t < s2.size(); t++)
        if (rows[s2[t]][c] >= 0) { colB[c] = wb++; break; }
    }
    A.width = wa;
    B.width = wb;
    A.rows.resize(s1.size());
    B.rows.resize(s2.size());
#pragma omp parallel for schedule(dynamic, 8)
    for (int t = 0; t < (int)s1.size(); t++) {
      A.rows[t].assign(wa, -1);
      const int32_t *src = rows[s1[t]].data();
      for (int c = 0; c < width; c++)
        if (colA[c] >= 0) A.rows[t][colA[c]] = src[c];
    }
#pragma omp parallel for schedule(dynamic, 8)
    for (int t = 0; t < (int)s2.size(); t++) {
      B.rows[t].assign(wb, -1);
      const int32_t *src = rows[s2[t]].data();
      for (int c = 0; c < width; c++)
        if (colB[c] >= 0) B.rows[t][colB[c]] = src[c];
    }
    buildProfile(A, S);
    buildProfile(B, S);
    Path path;
    std::vector<float> extra;
    if (P.useCons && (int64_t)wa * wb <= 12000000LL) {
      int visited = 0;
      consistencyExtra(A, B, L, S, P, extra, visited);
      profileDP(A, B, visited > 0 ? &extra : NULL, P, path);
    } else {
      profileDP(A, B, NULL, P, path);
    }
    int mw = (int)path.a.size();
    std::vector<int32_t> mA(A.width, -1), mB(B.width, -1);
    for (int t = 0; t < mw; t++) {
      if (path.a[t] >= 0) mA[path.a[t]] = t;
      if (path.b[t] >= 0) mB[path.b[t]] = t;
    }
    std::vector<int32_t> offA, lA, offB, lB;
    residueMaps(A, S, offA, lA);
    residueMaps(B, S, offB, lB);
    double newScore = 0.0;
    for (size_t t = 0; t < cross.size(); t++) {
      int32_t e = cross[t];
      int a = L.xa[e], b = L.ya[e];
      const int32_t *ma, *mb, *pa, *pb;
      if (idxA[a] >= 0) {
        ma = &lA[offA[idxA[a]]];
        mb = &lB[offB[idxB[b]]];
        pa = &L.pa[L.off[e]];
        pb = &L.pb[L.off[e]];
      } else {
        ma = &lA[offA[idxA[b]]];
        mb = &lB[offB[idxB[a]]];
        pa = &L.pb[L.off[e]];
        pb = &L.pa[L.off[e]];
      }
      int cn = L.cnt[e];
      float ww = L.w[e];
      const int8_t *pw = &L.pw[L.off[e]];
      const double oe = P.objexp;
      for (int k = 0; k < cn; k++) {
        int32_t ca = ma[pa[k]], cb = mb[pb[k]];
        if (ca < 0 || cb < 0) continue;
        int32_t u = mA[ca], v = mB[cb];
        if (u >= 0 && u == v) {
          double w = (double)pw[k] * (1.0 / 127.0);
          newScore += ww * ((oe == 1.0) ? w : std::pow(w, oe));
        }
      }
    }
    if (newScore <= oldScore + 1e-9) return false;
    growCap(mw);
#pragma omp parallel for schedule(dynamic, 4)
    for (int i = 0; i < n; i++) {
      int32_t *dst = rows[i].data();
      for (int c = 0; c < cap; c++) dst[c] = -1;
    }
#pragma omp parallel for schedule(dynamic, 8)
    for (int t = 0; t < (int)A.mem.size(); t++) {
      int32_t *dst = rows[A.mem[t]].data();
      const int32_t *src = A.rows[t].data();
      for (int c = 0; c < mw; c++) {
        int32_t k = path.a[c];
        if (k >= 0) dst[c] = src[k];
      }
    }
#pragma omp parallel for schedule(dynamic, 8)
    for (int t = 0; t < (int)B.mem.size(); t++) {
      int32_t *dst = rows[B.mem[t]].data();
      const int32_t *src = B.rows[t].data();
      for (int c = 0; c < mw; c++) {
        int32_t k = path.b[c];
        if (k >= 0) dst[c] = src[k];
      }
    }
    width = mw;
    rebuildMaps();
    rebuildCounts();
    fsa += newScore - oldScore;
    return true;
  }
};

void refine(const Seqs &S, const Params &P, const Library &L,
            std::vector<int32_t> &left, std::vector<int32_t> &right,
            std::vector<std::vector<int32_t> > &rows, int &width) {
  Refiner R(S, P, L, rows, width);
  if (P.verbose)
    fprintf(stderr, "tessera: start FSA %.1f width %d\n", R.fsa, width);
  const int n = S.n;
  const int BT = std::max(1, omp_get_max_threads()) * 8;
  for (int round = 0; round < P.rounds; round++) {
    bool improved = false;
    const double before = R.fsa;
    if (P.subMoves && n <= P.subMax) {
      std::vector<int32_t> order(n - 1);
      for (int i = 0; i < n - 1; i++) order[i] = i;
      std::shuffle(order.begin(), order.end(), R.rng);
      for (size_t t = 0; t < order.size(); t++) {
        if (P.left() < 0.2 * P.budget) break;
        if (R.subMove(n + order[t], left, right)) improved = true;
      }
      if (P.verbose)
        fprintf(stderr, "tessera:   subtree FSA %.1f width %d\n", R.fsa, width);
    }
    if (P.projMoves && n > 2) {
      std::vector<int32_t> order(n);
      for (int i = 0; i < n; i++) order[i] = i;
      std::shuffle(order.begin(), order.end(), R.rng);
      const int PT = std::max(1, omp_get_max_threads()) * 4;
      std::vector<Refiner::ProjProposal> pprops(PT);
      for (int s0 = 0; s0 < n; s0 += PT) {
        if (P.left() < 0.20 * P.budget) break;
        R.rebuildMaps();
        R.fsa = R.totalFSA();
        int bmax = std::min(PT, n - s0);
        std::vector<int> accepted;
#pragma omp parallel for schedule(dynamic, 1)
        for (int t = 0; t < bmax; t++)
          R.projectSeq(order[s0 + t], pprops[t]);
        for (int t = 0; t < bmax; t++)
          if (R.applyProj(pprops[t])) improved = true;
      }
      if (P.verbose)
        fprintf(stderr, "tessera:   project FSA %.1f width %d\n", R.fsa, width);
    }
    if (P.seqMoves && n > 2) {
      std::vector<int32_t> order(n);
      for (int i = 0; i < n; i++) order[i] = i;
      std::shuffle(order.begin(), order.end(), R.rng);
      const int BT = std::max(1, omp_get_max_threads()) * 4;
      std::vector<Refiner::Proposal> props(BT);
      std::vector<Refiner::Proposal> acc;
      for (int s0 = 0; s0 < n; s0 += BT) {
        if (P.left() < 0.15 * P.budget) break;
        R.rebuildMaps();
        R.rebuildCounts();
        R.buildTab();
        R.fsa = R.totalFSA();
        int bmax = std::min(BT, n - s0);
        acc.clear();
        const int nAlt = P.altScore > 1 ? P.altScore : 1;
#pragma omp parallel for schedule(dynamic, 1)
        for (int t = 0; t < bmax; t++) {
          int x = order[s0 + t];
          Refiner::Proposal best;
          for (int v = 0; v < nAlt; v++) {
            Params Pv = P;
            if (v == 1) { Pv.go *= 1.8f; Pv.lam *= 0.55f; }
            else if (v == 2) { Pv.go *= 0.55f; Pv.lam *= 1.7f; }
            else if (v == 3) { Pv.ge *= 2.5f; }
            else if (v == 4) { Pv.freeEnds = P.freeEnds ? 0 : 1; }
            else if (v == 5) { Pv.freeEnds = P.freeEnds ? 0 : 1; Pv.go *= 1.6f; }
            Refiner::Proposal pr;
            R.proposeSeq(x, pr, v == 0 ? NULL : &Pv);
            if (pr.newScore > best.newScore) best = std::move(pr);
          }
          props[t] = std::move(best);
        }
        for (int t = 0; t < bmax; t++) {
          if (props[t].pa.empty()) continue;
          if (props[t].newScore > R.seqEntryScore(props[t].x) + 1e-9)
            acc.push_back(props[t]);
        }
        if (!acc.empty()) {
          R.applyBatch(acc);
          improved = true;
        }
      }
      if (P.verbose)
        fprintf(stderr, "tessera:   sequence FSA %.1f width %d\n", R.fsa, width);
    }
    R.rebuildMaps();
    double exact = R.totalFSA();
    double relgain = (exact - before) / std::max(1.0, std::fabs(before));
    if (P.verbose)
      fprintf(stderr, "tessera: round %d FSA %.1f (book %.1f) width %d\n", round,
              exact, R.fsa, width);
    R.fsa = exact;
    if (!improved || relgain < 1e-4) break;
  }
  for (int i = 0; i < n; i++) rows[i].resize(width);
}
