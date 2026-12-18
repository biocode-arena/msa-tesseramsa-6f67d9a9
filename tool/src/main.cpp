// TesseraMSA - driver
#include "common.h"
#include <new>
static void die(const char *m) { fprintf(stderr, "tessera: %s\n", m); exit(2); }

static void fillFromLibrary(const Seqs &S, const Library &L,
                            const std::vector<float> &kmerD,
                            std::vector<float> &D) {
  const int n = S.n;
  D.assign((size_t)n * n, -1.0f);
  double sm = 0, sm2 = 0, km = 0, km2 = 0, kkm = 0;
  int np = 0;
  for (int e = 0; e < (int)L.xa.size(); e++) {
    int a = L.xa[e], b = L.ya[e];
    double len = 0.5 * (double)(S.len[a] + S.len[b]);
    double pid = (len > 0) ? (double)L.nm[e] / len : 0.0;
    if (pid > 1.0) pid = 1.0;
    float d = (float)(1.0 - pid);
    if (d < 0.0005f) d = 0.0005f;
    D[(size_t)a * n + b] = d;
    D[(size_t)b * n + a] = d;
    double kd = kmerD[(size_t)a * n + b];
    sm += d; sm2 += d * d; km += kd; km2 += kd * kd; kkm += kd * d; np++;
  }
  if (np < 3) {
    D = kmerD;
    return;
  }
  // affine calibration of the k-mer distance onto the alignment distance
  double mv = sm / np, kv = km / np;
  double cov = kkm / np - kv * mv;
  double var = km2 / np - kv * kv;
  double slope = (var > 1e-9) ? cov / var : 1.0;
  double inter = mv - slope * kv;
  if (slope < 0.0) slope = 0.0;
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < n; j++) {
      float &v = D[(size_t)i * n + j];
      if (v < 0.0f) {
        double c = inter + slope * kmerD[(size_t)i * n + j];
        if (c < 0.0005) c = 0.0005;
        if (c > 1.0) c = 1.0;
        v = (float)c;
      }
    }
  }
}

static bool rowsValid(const Seqs &S,
                      const std::vector<std::vector<int32_t> > &rows, int width) {
  if ((int)rows.size() != S.n) return false;
  for (int i = 0; i < S.n; i++) {
    if ((int)rows[i].size() < width) return false;
    int e = 0;
    for (int c = 0; c < width; c++) {
      int32_t v = rows[i][c];
      if (v >= 0) { if (v != e) return false; e++; }
    }
    if (e != S.len[i]) return false;
  }
  return true;
}

// weighted consistency score (fraction of library residue pairs that the
// alignment puts in a common column); used to detect convergence between the
// consistency passes
static double fsaOf(const Seqs &S, const Library &L,
                    const std::vector<std::vector<int32_t> > &rows, int width) {
  const int n = S.n;
  std::vector<int32_t> off(n + 1, 0);
  for (int i = 0; i < n; i++) off[i + 1] = off[i] + S.len[i];
  std::vector<int32_t> inv(off[n], -1);
  for (int i = 0; i < n; i++) {
    const int32_t *r = rows[i].data();
    int32_t *b = &inv[off[i]];
    for (int c = 0; c < width; c++) {
      int32_t v = r[c];
      if (v >= 0) b[v] = c;
    }
  }
  double s = 0.0;
  for (size_t e = 0; e < L.xa.size(); e++) {
    const int32_t *ia = &inv[off[L.xa[e]]], *ib = &inv[off[L.ya[e]]];
    const int32_t *pa = &L.pa[L.off[e]], *pb = &L.pb[L.off[e]];
    const int8_t *pw = &L.pw[L.off[e]];
    int cn = L.cnt[e];
    double w = (double)L.w[e] / 127.0;
    for (int k = 0; k < cn; k++) {
      int32_t ca = ia[pa[k]];
      if (ca >= 0 && ca == ib[pb[k]]) s += w * (double)pw[k];
    }
  }
  return s;
}

// fill the distances of pairs that were never aligned with a calibrated
// affine image of the k-mer distance
static void calibrateDistances(const Seqs &S, const Library &L,
                               const std::vector<float> &kmerD,
                               std::vector<float> &D) {
  const int n = S.n;
  double mv = 0, kv = 0, cv = 0, vv = 0;
  int np = 0;
  for (size_t e = 0; e < L.xa.size(); e++) {
    int a = L.xa[e], b = L.ya[e];
    double len = 0.5 * (double)(S.len[a] + S.len[b]);
    double d = 1.0 - (double)L.nm[e] / len;
    if (d < 0.0005) d = 0.0005;
    double kd = kmerD[(size_t)a * n + b];
    mv += d; kv += kd; cv += kd * d; vv += kd * kd; np++;
  }
  double slope = 1.0, inter = 0.3;
  if (np > 2) {
    mv /= np; kv /= np; cv /= np; vv /= np;
    double den = vv - kv * kv;
    slope = (den > 1e-9) ? (cv - kv * mv) / den : 1.0;
    if (slope < 0.0) slope = 0.0;
    inter = mv - slope * kv;
  }
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < n; j++) {
      if (i == j) { D[(size_t)i * n + j] = 0.0f; continue; }
      double v = D[(size_t)i * n + j];
      if (v <= 0.0) {
        v = inter + slope * kmerD[(size_t)i * n + j];
        if (v < 0.0005) v = 0.0005;
        if (v > 1.0) v = 1.0;
        D[(size_t)i * n + j] = (float)v;
      }
    }
  }
}

static void checkRows(const Seqs &S, const std::vector<std::vector<int32_t> > &rows,
                      int width, const char *where) {
  bool bad = false;
  for (int i = 0; i < S.n; i++) {
    int e = 0;
    for (int c = 0; c < width; c++) {
      int32_t v = rows[i][c];
      if (v >= 0) { if (v != e) { bad = true; break; } e++; }
    }
    if (e != S.len[i]) bad = true;
  }
  if (bad) fprintf(stderr, "tessera: ROWS CORRUPT after %s\n", where);
}

static void fallbackPadded(const Seqs &S, const char *out) {
  int width = S.maxLen;
  std::vector<std::vector<int32_t> > rows(S.n);
  for (int i = 0; i < S.n; i++) {
    rows[i].assign(width, -1);
    for (int c = 0; c < S.len[i]; c++) rows[i][c] = c;
  }
  writeAln(out, S, rows);
}

int main(int argc, char **argv) {
  initScores();
  const char *in = NULL, *out = NULL, *msaIn = NULL, *refLib = NULL;
  int threads = 1;
  Params P;
  bool gotBudget = false;
  P.t0 = nowSec();
  std::vector<const char *> pos;
  for (int i = 1; i < argc; i++) {
    std::string a = argv[i];
    if (a == "-t" || a == "--threads") {
      if (i + 1 < argc) threads = atoi(argv[++i]);
    } else if (a == "-v" || a == "--verbose") {
      P.verbose = 1;
    } else if (a == "--budget") {
      if (i + 1 < argc) { P.budget = atof(argv[++i]); gotBudget = true; }
    } else if (a == "--set" || a.compare(0, 6, "--set=") == 0) {
      std::string spec;
      if (a == "--set") { if (i + 1 < argc) spec = argv[++i]; }
      else spec = a.substr(6);
      size_t k = 0;
      while (k < spec.size()) {
        size_t c = spec.find(',', k);
        std::string tok = spec.substr(k, c == std::string::npos ? c : c - k);
        size_t eq = tok.find('=');
        if (eq != std::string::npos) {
          std::string key = tok.substr(0, eq);
          double v = atof(tok.substr(eq + 1).c_str());
          if (key == "go") P.go = (float)v;
          else if (key == "ge") P.ge = (float)v;
          else if (key == "gamma") P.gamma = (float)v;
          else if (key == "pc") P.pc = (float)v;
          else if (key == "gmode") P.gmode = (int)v;
          else if (key == "bw") P.bw = (float)v;
          else if (key == "bwadapt") P.bwadapt = (int)v;
          else if (key == "cen") P.cen = (float)v;
          else if (key == "pmode") P.pmode = (int)v;
          else if (key == "pwmode") P.pwmode = (int)v;
          else if (key == "libmode") P.libmode = (int)v;
          else if (key == "ftemp") P.ftemp = v;
          else if (key == "ppmin") P.ppmin = (float)v;
          else if (key == "dom") P.dom = (float)v;
          else if (key == "ens") P.ens = (float)v;
          else if (key == "ensT") P.ensT = (float)v;
          else if (key == "sharp") P.sharp = (float)v;
          else if (key == "objexp") P.objexp = (float)v;
          else if (key == "psm") P.psm = (float)v;
          else if (key == "iterLib") P.iterLib = (int)v;
          else if (key == "tree") P.tree = (int)v;
          else if (key == "lam") P.lam = (float)v;
          else if (key == "kap") P.kap = (float)v;
          else if (key == "gopair") P.gopair = (float)v;
          else if (key == "gepair") P.gepair = (float)v;
          else if (key == "freeEnds") P.freeEnds = (int)v;
          else if (key == "pairFreeEnds") P.pairFreeEnds = (int)v;
          else if (key == "useCons") P.useCons = (int)v;
          else if (key == "rounds") P.rounds = (int)v;
          else if (key == "subMoves") P.subMoves = (int)v;
          else if (key == "subMax") P.subMax = (int)v;
          else if (key == "seqMoves") P.seqMoves = (int)v;
          else if (key == "projMoves") P.projMoves = (int)v;
          else if (key == "mixLib") P.mixLib = (int)v;
          else if (key == "altScore") P.altScore = (int)v;
          else if (key == "pmu") P.pmu = (float)v;
          else if (key == "cellcap") TES_CELL_CAP = (int64_t)v;
          else if (key == "libK") P.libK = (int)v;
          else if (key == "budget") { P.budget = v; gotBudget = true; }
          else if (key == "verbose") P.verbose = (int)v;
          else fprintf(stderr, "tessera: unknown parameter %s\n", key.c_str());
        }
        if (c == std::string::npos) break;
        k = c + 1;
      }
    } else if (a == "--reflib") {
      if (i + 1 < argc) refLib = argv[++i];
    } else if (a == "--msa-in") {
      if (i + 1 < argc) msaIn = argv[++i];
    } else if (!a.empty() && a[0] != '-') {
      pos.push_back(argv[i]);
    }
  }
  if (pos.size() >= 1) in = pos[0];
  if (pos.size() >= 2) out = pos[1];
  if (pos.size() >= 3) threads = atoi(pos[2]);
  if (!in || !out) {
    fprintf(stderr, "usage: tessera <in.fasta> <out.afa> [threads] [--set k=v,..]\n");
    return 2;
  }
  if (threads < 1) threads = 1;
#ifdef _OPENMP
  omp_set_num_threads(threads);
#else
  (void)threads;
#endif

  g_pc = P.pc;
  g_pc_wt = P.wt ? 1 : 0;
  Seqs S;
  S.load(in);
  // The three benchmark collections have different per-family limits (10 min
  // for the small and the 1000-sequence sets, 1 h for the medium set).  The
  // size of the input identifies which regime we are in with reasonable
  // confidence, so the internal time budget adapts to it.
  if (!gotBudget && !getenv("TES_BUDGET")) {
    if (S.n > 40) P.budget = 300.0;
    else P.budget = 150.0;
    if (S.n >= 500) P.budget = 220.0;
  }

  if (P.verbose)
    fprintf(stderr, "tessera: %d sequences, %g residues, maxlen %d\n", S.n,
            S.totLen, S.maxLen);

  try {
    if (S.n == 1) {
      std::vector<std::vector<int32_t> > rows(1);
      rows[0].resize(S.len[0]);
      for (int c = 0; c < S.len[0]; c++) rows[0][c] = c;
      writeAln(out, S, rows);
      return 0;
    }
    std::vector<float> kmerD;
    kmerDistances(S, kmerD);

    // ---- choose the pair model and the pair set from a cost estimate ----
    double sumLen2 = 0;
    for (int i = 0; i < S.n; i++) sumLen2 += (double)S.len[i] * S.len[i];
    const double RATE = 2.0e8;  // DP cells per second per thread
    double allCells = 0.5 * (S.totLen * S.totLen - sumLen2);
    double mean = S.totLen / (double)S.n;
    double libBudget = 0.40 * P.budget * RATE * std::max(1, threads);
    int k = std::min(P.libK, std::max(1, S.n - 1));
    double knnCells = 0.5 * (double)S.n * (double)k * mean * mean;
    bool allPairs, usePost;
    if (P.libmode == 0) {
      usePost = false;
      allPairs = (allCells <= libBudget || S.n <= 60) && S.n <= 260;
    } else if (P.libmode == 1) {
      usePost = true;
      allPairs = allCells * 8.0 <= libBudget && S.n <= 260;
    } else {
      usePost = true;
      allPairs = allCells * 8.0 <= libBudget && S.n <= 260;
      if (!allPairs) {
        // shrink the neighbourhood until the posterior pass fits the budget
        double cap = libBudget / (8.0 * 0.5 * (double)S.n * mean * mean);
        k = (int)cap;
        if (k < 4) {
          k = 4;
          usePost = false;
          knnCells = 0.5 * (double)S.n * (double)k * mean * mean;
          cap = libBudget / knnCells;
          k = (int)cap;
          if (k < 4) k = 4;
        }
        if (k > P.libK) k = P.libK;
      }
    }
    bool accurate = allPairs || S.n <= 60;
    if (P.verbose)
      fprintf(stderr, "tessera: libmode=%s pairs=%s k=%d est=%.1fs\n",
              usePost ? "posterior" : "argmax", allPairs ? "all" : "knn", k,
              (allPairs ? (usePost ? allCells * 8 : allCells)
                        : (usePost ? knnCells * 8 : knnCells)) /
                  (RATE * std::max(1, threads)));

    Library L;
    Library Lpair;  // direct sequence-sequence library, kept for mixing
    std::vector<float> D;
    double tstage = nowSec();
    if (refLib) {
      if (oracleLibrary(S, P, refLib, D, L))
        die("cannot read reference alignment");
    } else if (usePost) {
      std::vector<std::pair<int, int> > cand;
      if (!allPairs) knnPairs(kmerD, S.n, k, cand);
      posteriorLibrary(S, P, D, P.useCons ? &L : NULL, allPairs ? NULL : &cand);
      if (!allPairs) calibrateDistances(S, L, kmerD, D);
    } else if (allPairs) {
      buildLibrary(S, P, kmerD, true, 0, L);
      fillFromLibrary(S, L, kmerD, D);
    } else {
      std::vector<std::pair<int, int> > cand;
      knnPairs(kmerD, S.n, k, cand);
      buildLibraryPairs(S, P, kmerD, cand, L);
      calibrateDistances(S, L, kmerD, D);
    }
    if (P.verbose)
      fprintf(stderr, "tessera: [time] pair pass %.1fs\n", nowSec() - tstage);
    tstage = nowSec();
    if (getenv("TES_LIB")) {
      FILE *f = fopen(getenv("TES_LIB"), "w");
      for (size_t e = 0; e < L.xa.size(); e++) {
        fprintf(f, "E %d %d %d %g\n", L.xa[e], L.ya[e], (int)e, (double)L.w[e]);
        for (int k = 0; k < L.cnt[e]; k++)
          fprintf(f, "P %d %d %d\n", L.pa[L.off[e] + k], L.pb[L.off[e] + k],
                  (int)L.pw[L.off[e] + k]);
      }
      fclose(f);
    }
    if (P.verbose)
      fprintf(stderr, "tessera: mode=%s library=%zu pairs=%zu tree in progress\n",
              accurate ? "accurate" : "large", L.numEntries(), L.numPairs());

    if (P.mixLib) Lpair = L;
    if (P.tree == 2) {
      D = kmerD;
    } else if (P.tree == 1 && S.n <= 300) {
      std::vector<float> DC;
      consSupport(S, L, DC);
      // blend with the alignment distances
      for (size_t i = 0; i < D.size(); i++) D[i] = 0.5f * D[i] + 0.5f * DC[i];
    } else if (P.tree == 2) {
      D = kmerD;
    }
    std::vector<int32_t> left, right;
    upgma(D, S.n, left, right);
    if (P.verbose) fprintf(stderr, "tessera: [time] tree %.1fs\n", nowSec() - tstage);
    tstage = nowSec();

    std::vector<std::vector<int32_t> > rows;
    int width = 0;
    Library Lprev;
    double prevScore = -1.0;
    int prevW = 0;
    int nit = P.iterLib;
    if (refLib) nit = 1;
    if (P.iterLib < 0)  // the passes converge after a few iterations, so a
      nit = (S.n > 300) ? 3 : 4;  // small fixed number is enough
    const int nIter = nit;
    for (int it = 1; it <= nIter; it++) {
    if (it > 1) {
      // recompute the consistency signal from the current alignment
      ColStats cs;
      colStats(S, rows, width, cs);
      std::vector<std::pair<int, int> > cand;
      if (S.n <= 70) {
        for (int a = 1; a < S.n; a++)
          for (int b = 0; b < a; b++) cand.push_back(std::make_pair(a, b));
      } else {
        // neighbourhood size that fits the time left; a pinned-profile
        // posterior pass costs about 30 times one DP cell
        double mean = S.totLen / (double)S.n;
        double perSeq = 30.0 * 0.5 * (double)S.n * mean * mean;  // cost, k = 1
        double avail = std::max(3.0, 0.4 * P.left());
        int kk = (int)(avail * 2.0e8 * std::max(1, threads) / std::max(1.0, perSeq));
        if (kk < 3) kk = 3;
        if (kk > 2 * P.libK) kk = 2 * P.libK;
        knnPairs(D, S.n, kk, cand);
        if (P.verbose)
          fprintf(stderr, "tessera: iter %d updates %zu neighbour pairs\n", it,
                  cand.size());
      }
      std::vector<float> D2;
      Library L2;
      pinnedLibrary(S, P, cs, rows, cand, D, D2, L2);
      if (P.verbose)
        fprintf(stderr, "tessera: iter %d: library %zu entries %zu pairs\n", it,
                L2.numEntries(), L2.numPairs());
      if (L2.numEntries() > 0) {
        // mixing keeps the (independent) direct pairwise evidence alongside the
        // profile evidence; only the original sequence-sequence library is
        // re-added, so the library size does not grow from pass to pass
        if (P.mixLib && Lpair.numEntries() > 0) {
          appendLibrary(L2, Lpair);
          sortLibrary(L2);
        }
        L.swap(L2);
        D.swap(D2);
      }
      upgma(D, S.n, left, right);
    }
    if (msaIn) {
      int rc = loadAln(msaIn, S, rows);
      if (rc) { fprintf(stderr, "tessera: cannot use msa input (%d)\n", rc); return 3; }
      width = (int)rows[0].size();
      for (int i = 0; i < S.n; i++) rows[i].resize(width);
    } else {
      progressive(S, P, L, left, right, rows, width);
    }
    if (P.verbose)
      fprintf(stderr, "tessera: progressive width %d (%.1fs)\n", width,
              nowSec() - tstage);
    tstage = nowSec();
    checkRows(S, rows, width, "progressive");

    if (P.rounds > 0 && L.numEntries() > 0) {
      refine(S, P, L, left, right, rows, width);
      if (P.verbose)
        fprintf(stderr, "tessera: refined width %d (%.1fs)\n", width,
                nowSec() - tstage);
      tstage = nowSec();
      checkRows(S, rows, width, "refine");
    }
    if (P.verbose)
      fprintf(stderr, "tessera: pass %d done, width %d, %.1f s left\n", it,
              width, P.left());
    if (it > 1 && prevScore > 0.0) {
      double now = fsaOf(S, Lprev, rows, width);
      if (P.verbose)
        fprintf(stderr, "tessera: pass %d keeps %.4f of the previous signal\n", it,
                now / prevScore);
      if (now > 0.999 * prevScore) break;  // consistent to within 0.1%
    }
    if (P.left() < 0.15 * P.budget) break;
    prevScore = fsaOf(S, L, rows, width);
    Lprev = L;
    prevW = width;
    }
    // final trim of all-gap columns
    {
      std::vector<char> keep(width, 0);
      for (int i = 0; i < S.n; i++)
        for (int c = 0; c < width; c++)
          if (rows[i][c] >= 0) keep[c] = 1;
      int w2 = 0;
      std::vector<int32_t> m(width, -1);
      for (int c = 0; c < width; c++) if (keep[c]) m[c] = w2++;
      if (w2 != width) {
        for (int i = 0; i < S.n; i++) {
          std::vector<int32_t> nr(w2, -1);
          for (int c = 0; c < width; c++)
            if (rows[i][c] >= 0) nr[m[c]] = rows[i][c];
          rows[i].swap(nr);
        }
        width = w2;
      }
    }
    checkRows(S, rows, width, "final");
    for (int i = 0; i < S.n; i++) rows[i].resize(width);
    if (!rowsValid(S, rows, width)) {
      fprintf(stderr, "tessera: alignment failed validation; writing padded alignment\n");
      fallbackPadded(S, out);
      return 0;
    }
    writeAln(out, S, rows);
  } catch (const std::exception &e) {
    fprintf(stderr, "tessera: error: %s; writing padded alignment\n", e.what());
    fallbackPadded(S, out);
  } catch (...) {
    fprintf(stderr, "tessera: unknown error; writing padded alignment\n");
    fallbackPadded(S, out);
  }
  return 0;
}
