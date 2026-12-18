// TesseraMSA - consistency accumulation and progressive alignment
#include "common.h"

// residue -> column maps for all members of a group
void residueMaps(const Group &G, const Seqs &S, std::vector<int32_t> &off,
                        std::vector<int32_t> &buf) {
  const int m = G.nseq();
  off.assign(m + 1, 0);
  for (int r = 0; r < m; r++) off[r + 1] = off[r] + S.len[G.mem[r]];
  buf.assign(off[m], -1);
  for (int r = 0; r < m; r++) {
    const int32_t *row = G.rows[r].data();
    int32_t *b = &buf[off[r]];
    for (int c = 0; c < G.width; c++) {
      int32_t v = row[c];
      if (v >= 0) b[v] = c;
    }
  }
}

// consistency bonus matrix for the merge of A and B:
//   bonus(i,j) = lam * K(i,j) / (mA(i) * occB(j) + kap)
// K(i,j) = weight of library pairs that put a residue of column i together
// with a residue of column j; mA(i)*occB(j) estimates the weight of library
// pairs that could (i.e. both have a residue in those columns).
void consistencyExtra(const Group &A, const Group &B, const Library &L,
                             const Seqs &S, const Params &P,
                             std::vector<float> &extra, int &visited,
                             float *cover) {
  const int p = A.width, q = B.width;
  const int n = S.n;
  extra.assign((size_t)p * q, 0.0f);
  std::vector<int32_t> idxB(n, -1);
  for (size_t r = 0; r < B.mem.size(); r++) idxB[B.mem[r]] = (int32_t)r;
  std::vector<int32_t> offA, mapA, offB, mapB;
  residueMaps(A, S, offA, mapA);
  residueMaps(B, S, offB, mapB);
  std::vector<float> mA(p, 0.0f);
  double sumOccB = 0.0;
  for (int j = 0; j < q; j++) sumOccB += B.occ[j];
  visited = 0;
  for (size_t r = 0; r < A.mem.size(); r++) {
    int x = A.mem[r];
    const std::vector<int32_t> &es = L.ent[x];
    if (es.empty()) continue;
    const int32_t *mx = &mapA[offA[r]];
    float totW = 0.0f;
    for (size_t t = 0; t < es.size(); t++) {
      int32_t e = es[t];
      bool xHi = (L.xa[e] == x);
      int other = xHi ? L.ya[e] : L.xa[e];
      int32_t s2 = idxB[other];
      if (s2 < 0) continue;
      float ww = L.w[e];
      const int32_t *my = &mapB[offB[s2]];
      const int32_t *px = xHi ? &L.pa[L.off[e]] : &L.pb[L.off[e]];
      const int32_t *py = xHi ? &L.pb[L.off[e]] : &L.pa[L.off[e]];
      const int8_t *pw = &L.pw[L.off[e]];
      int cn = L.cnt[e];
      visited++;
      totW += ww;
      int lastI = -1;
      float *Krow = NULL;
      for (int k = 0; k < cn; k++) {
        int32_t i = mx[px[k]];
        int32_t j = my[py[k]];
        if (i < 0 || j < 0) continue;
        if (i != lastI) { Krow = &extra[(size_t)i * q]; lastI = i; }
        Krow[j] += (float)pw[k] * (1.0f/127.0f);
      }
    }
    if (totW <= 0.0f) continue;
    const int32_t *rowA = A.rows[r].data();
    for (int c = 0; c < p; c++)
      if (rowA[c] >= 0) mA[c] += totW;
  }
  if (cover) *cover = visited > 0 ? (float)visited / (float)((double)A.mem.size() * B.mem.size()) : 0.0f;
  const float lam = P.lam, kap = P.kap;
  double sumK = 0.0, sumM = 0.0;
  if (P.cen > 0.0f) {
    for (int i = 0; i < p; i++) {
      if (mA[i] <= 0.0f) continue;
      const float *e = &extra[(size_t)i * q];
      double si = 0.0;
      for (int j = 0; j < q; j++) si += e[j];
      sumK += si;
      sumM += (double)mA[i] * sumOccB;
    }
  }
  const float rho = (sumM > 0.0) ? (float)(sumK / sumM) : 0.0f;
  for (int i = 0; i < p; i++) {
    float mi = mA[i];
    float *e = &extra[(size_t)i * q];
    if (mi <= 0.0f) {
      memset(e, 0, sizeof(float) * q);
      continue;
    }
    for (int j = 0; j < q; j++) {
      float k = e[j];
      float meff = mi * B.occ[j];
      float v = (k - P.cen * rho * meff) * lam / (meff + kap);
      if (v > lam) v = lam;
      if (v < -lam) v = -lam;
      e[j] = v;
    }
  }
}



static bool checkGroup(const Group &G, const Seqs &S, const char *where) {
  for (size_t r = 0; r < G.mem.size(); r++) {
    int expect = 0;
    const int32_t *row = G.rows[r].data();
    for (int c = 0; c < G.width; c++) {
      int32_t v = row[c];
      if (v < 0) continue;
      if (v != expect) {
        fprintf(stderr, "TESSERA BUG at %s: seq %d row col %d has residue %d expected %d\n",
                where, G.mem[r], c, v, expect);
        return false;
      }
      expect++;
    }
    if (expect != S.len[G.mem[r]]) {
      fprintf(stderr, "TESSERA BUG at %s: seq %d has %d of %d residues\n",
              where, G.mem[r], expect, S.len[G.mem[r]]);
      return false;
    }
  }
  return true;
}

void progressive(const Seqs &S, const Params &P, const Library &L,
                 const std::vector<int32_t> &left,
                 const std::vector<int32_t> &right,
                 std::vector<std::vector<int32_t> > &rows, int &width) {
  const int n = S.n;
  const int nint = n - 1;
  std::vector<Group *> grp(2 * n - 1, NULL);
  // generations
  std::vector<int32_t> gen(2 * n - 1, 0);
  int maxGen = 0;
  for (int k = 0; k < nint; k++) {
    int node = n + k;
    int g = 1 + std::max(gen[left[k]], gen[right[k]]);
    gen[node] = g;
    if (g > maxGen) maxGen = g;
  }
  std::vector<std::vector<int32_t> > byGen(maxGen + 1);
  for (int i = 0; i < n; i++) byGen[0].push_back(i);
  for (int k = 0; k < nint; k++) byGen[gen[n + k]].push_back(n + k);

  const int64_t consCap = 12000000LL;  // max cells carrying consistency
  for (int g = 0; g <= maxGen; g++) {
    std::vector<int32_t> &nodes = byGen[g];
    if (nodes.empty()) continue;
    if (g == 0) {
      for (size_t t = 0; t < nodes.size(); t++) {
        int id = nodes[t];
        Group *G = new Group();
        G->mem.push_back(id);
        G->width = S.len[id];
        G->rows.resize(1);
        G->rows[0].resize(G->width);
        for (int c = 0; c < G->width; c++) G->rows[0][c] = c;
        buildProfile(*G, S);
        grp[id] = G;
      }
      continue;
    }
    bool useCons = P.useCons && L.numEntries() > 0;
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t t = 0; t < nodes.size(); t++) {
      int node = nodes[t];
      int a = left[node - n], b = right[node - n];
      Group *A = grp[a], *B = grp[b];
      Path path;
      std::vector<float> extra;
      Params P2 = P;
      if (useCons && (int64_t)A->width * B->width <= consCap) {
        int visited = 0;
        float cover = 0.0f;
        consistencyExtra(*A, *B, L, S, P, extra, visited, &cover);
        if (visited > 0) {
          if (P.bwadapt) {
            float w = P.bw + (1.0f - cover) * (1.0f - P.bw);
            P2.bw = w * w;
          }
          profileDP(*A, *B, &extra, P2, path);
        } else {
          profileDP(*A, *B, NULL, P2, path);
        }
      } else {
        profileDP(*A, *B, NULL, P2, path);
      }
      Group *M = new Group();
      int w = (int)path.a.size();
      M->width = w;
      M->mem.reserve(A->mem.size() + B->mem.size());
      M->mem.insert(M->mem.end(), A->mem.begin(), A->mem.end());
      M->mem.insert(M->mem.end(), B->mem.begin(), B->mem.end());
      M->rows.resize(M->mem.size());
      int r = 0;
      for (size_t u = 0; u < A->mem.size(); u++, r++) {
        M->rows[r].resize(w);
        const int32_t *src = A->rows[u].data();
        int32_t *dst = M->rows[r].data();
        for (int c = 0; c < w; c++) {
          int32_t k = path.a[c];
          dst[c] = (k < 0) ? -1 : src[k];
        }
      }
      for (size_t u = 0; u < B->mem.size(); u++, r++) {
        M->rows[r].resize(w);
        const int32_t *src = B->rows[u].data();
        int32_t *dst = M->rows[r].data();
        for (int c = 0; c < w; c++) {
          int32_t k = path.b[c];
          dst[c] = (k < 0) ? -1 : src[k];
        }
      }
      buildProfile(*M, S);
      if (getenv("TES_CHECK")) checkGroup(*M, S, "merge");
      grp[node] = M;
      delete A;
      delete B;
      grp[a] = NULL;
      grp[b] = NULL;
    }
  }
  Group *root = grp[2 * n - 2];
  rows.assign(n, std::vector<int32_t>());
  for (size_t r = 0; r < root->mem.size(); r++)
    rows[root->mem[r]] = root->rows[r];
  width = root->width;
  delete root;
  grp[2 * n - 2] = NULL;
  for (size_t i = 0; i < grp.size(); i++) delete grp[i];
}
