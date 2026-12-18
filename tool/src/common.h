// TesseraMSA - common types, substitution matrix, declarations
#pragma once
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

static const int NA = 21;  // 0..19 = ARNDCEQGHILKMFPSTWYV, 20 = X
static const float NEGINF = -1e15f;

extern float BSf[NA][NA];
extern int BSi[NA][NA];
extern float BG[NA];
extern const char AAN[NA];

void initScores();
int encAA(int c);
double nowSec();

struct Seqs {
  int n = 0;
  std::vector<std::string> names;
  std::vector<std::vector<uint8_t> > s;  // encoded residues (0..20)
  std::vector<std::vector<char> > ch;    // original residue letters
  std::vector<int> len;
  std::vector<float> w;                  // sequence weights
  int maxLen = 0;
  double totLen = 0;
  void load(const char *path);
};

struct Params {
  float go = 6.0f;       // gap open for profile-profile DP
  float ge = 0.2f;       // gap extend for profile-profile DP
  float gamma = 1.0f;    // occupancy scaling of profile gap open
  float lam = 19.0f;     // consistency weight (BLOSUM62 units)
  float kap = 1.0f;      // shrinkage on consistency fractions
  float gopair = 21.0f;  // gap open for pairwise (library) DP
  float gepair = 1.0f;   // gap extend for pairwise DP
  float pc = 0.0f;       // pseudo-count strength (k = pc*sqrt(n) )
  int gmode = 1;         // 0 constant, 1 occupancy, 2 diversity/gap-freq
  int wt = 0;            // Henikoff sequence weighting of profiles
  float bw = 0.3f;      // weight of the BLOSUM profile term
  int bwadapt = 1;       // raise the BLOSUM weight when consistency is sparse
  float cen = 0.0f;      // subtract the background linkage from the bonus
  int pmode = 0;         // 0 average, 1 occupancy product scaling
  int pwmode = 1;        // library pair weights: 0 ones, 1 max(0,BS), 2 BS*id
  int libmode = 2;       // 0 argmax DP library, 1 pair HMM posteriors, 2 auto
  double ftemp = 3.6;    // posterior model temperature (2^(score/ftemp))
  float ppmin = 0.02f;   // report library pairs above this posterior
  float dom = 0.0f;     // keep pairs within this factor of their best partner
  float ens = 0.0f;     // weight ratio of the second ensemble model (0 = off)
  float ensT = 1.5f;    // temperature of the second ensemble model
  float sharp = 0.7f;    // posterior sharpening exponent for pair weights
  float objexp = 1.0f;   // extra exponent on pair weights in the acceptance objective
  float psm = 0.2f;      // pseudo-count strength of pinned profiles
  int iterLib = -1;      // consistency passes (-1 = auto by family size)
  int tree = 0;          // 0 pair identity, 1 consistency support, 2 k-mer
  int freeEnds = 0;      // end-gap-free profile alignments
  int pairFreeEnds = 1;  // end-gap-free pairwise alignments
  int useCons = 1;       // use consistency in progressive step
  int rounds = 3;        // refinement rounds
  int subMoves = 1;      // subtree-split moves in refinement
  int subMax = 300;      // largest family that gets subtree-split moves
  int seqMoves = 1;      // sequence-profile moves in refinement
  int mixLib = 0;        // keep the pairwise library alongside the pinned one
  int altScore = 1;      // alternative scoring settings tried per sequence move
  int projMoves = 0;     // exact consistency projection moves
  float pmu = 0.05f;     // occupancy penalty of the projection move
  int libK = 60;         // library neighbours per sequence (large sets)
  double budget = 200.0;  // wall clock budget in seconds
  double t0 = 0;
  int verbose = 0;
  double left() const { return budget - (nowSec() - t0); }
};

// ---------------------------------------------------------------- structures
struct Group {
  std::vector<int32_t> mem;  // sequence ids, row order
  int32_t width = 0;
  std::vector<std::vector<int32_t> > rows;  // rows[r][c] = residue index or -1
  std::vector<float> prof;                  // width*NA frequencies
  std::vector<float> occ;                   // width occupancy fraction
  std::vector<float> gp;                    // width gap-open scale (0..1)
  float totw = 0.0f;                        // sum of sequence weights
  int nseq() const { return (int)mem.size(); }
};

extern float g_pc;  // pseudo-count strength used by buildProfile
extern int g_pc_wt;   // use sequence weights in buildProfile
extern int64_t TES_CELL_CAP;  // DP cells materialised before banding
void buildProfile(Group &g, const Seqs &S);
void gapPropensity(const Group &g, const Seqs &S, std::vector<float> &p);

// one column of the merged alignment: index into A (or -1), index into B (or -1)
struct Path {
  std::vector<int32_t> a, b;
};

// core affine DP over a cell score matrix
void affineDP(int p, int q, const std::vector<float> &cell,
              const std::vector<float> &openA, const std::vector<float> &openB,
              float ge, bool freeEnds, Path &path, float *scoreOut);

void profileDP(const Group &A, const Group &B, const std::vector<float> *extra,
               const Params &P, Path &path);

int loadAln(const char *path, const Seqs &S,
            std::vector<std::vector<int32_t> > &rows);
void writeAln(const char *path, const Seqs &S,
              const std::vector<std::vector<int32_t> > &rows);

// ---------------------------------------------------------------- consistency
// Henikoff & Henikoff column-based sequence weights, mean normalised to 1
void seqWeights(const Seqs &S, const std::vector<std::vector<int32_t> > &rows,
                int width);

void residueMaps(const Group &G, const Seqs &S, std::vector<int32_t> &off,
                 std::vector<int32_t> &buf);

// ---------------------------------------------------------------- distances
// k-mer distances (dense symmetric n*n)
void kmerDistances(const Seqs &S, std::vector<float> &D);
// exact pairwise alignment based distances (dense symmetric n*n)
void pairDistances(const Seqs &S, const Params &P, std::vector<float> &D);
float pairAlign(const Seqs &S, int a, int b, const Params &P,
                std::vector<int32_t> *pa, std::vector<int32_t> *pb,
                int *nmatch, int *ncols);

void upgma(const std::vector<float> &D, int n, std::vector<int32_t> &left,
           std::vector<int32_t> &right, std::vector<float> *height = NULL);

// ---------------------------------------------------------------- library
struct Library {
  int n = 0;
  std::vector<std::vector<int32_t> > ent;  // per sequence: entry ids
  std::vector<int32_t> xa, ya;             // sequence ids of the entry (xa>ya)
  std::vector<int32_t> off, cnt;           // slice of pa/pb
  std::vector<int32_t> nm;                 // matched residues of the entry
  std::vector<float> w;                    // weight of the entry
  std::vector<int32_t> pa, pb;             // aligned residues of xa / ya
  std::vector<int8_t> pw;                  // weight of each residue pair
  void clear() {
    n = 0;
    ent.clear(); xa.clear(); ya.clear(); off.clear(); cnt.clear();
    nm.clear(); w.clear(); pa.clear(); pb.clear(); pw.clear();
  }
  void swap(Library &o) {
    std::swap(n, o.n);
    ent.swap(o.ent); xa.swap(o.xa); ya.swap(o.ya); off.swap(o.off);
    cnt.swap(o.cnt); nm.swap(o.nm); w.swap(o.w); pa.swap(o.pa);
    pb.swap(o.pb); pw.swap(o.pw);
  }
  size_t numEntries() const { return xa.size(); }
  size_t numPairs() const { return pa.size(); }
};

void consistencyExtra(const Group &A, const Group &B, const Library &L,
                      const Seqs &S, const Params &P,
                      std::vector<float> &extra, int &visited,
                      float *cover = NULL);

struct PostResult {
  std::vector<int32_t> ia, ib;  // residue pairs above the reporting floor
  std::vector<float> ip;        // their posterior pairing probabilities
  double expPairs = 0.0;        // expected number of aligned residue pairs
  double expMatch = 0.0;        // expected number of aligned identical pairs
};

void pairPosterior(const uint8_t *x, int p, const uint8_t *y, int q,
                   double temp, double gapOpen, double gapExt, double dom,
                   PostResult &out);
void pairPosteriorProf(const float *Ax, int p, const float *By, int q,
                       double temp, double gapOpen, double gapExt, double dom,
                       PostResult &out);
// column statistics of the current alignment, for pinned profiles
struct ColStats {
  int width = 0;
  std::vector<int32_t> cnt;   // width*NA raw residue counts
  std::vector<int32_t> nres;  // residues per column
  std::vector<int32_t> off;   // per sequence residue offset
  std::vector<int32_t> col;   // residue -> column (-1 none)
};
void colStats(const Seqs &S,
              const std::vector<std::vector<int32_t> > &rows, int width,
              ColStats &cs);
void pinnedLibrary(const Seqs &S, const Params &P, const ColStats &cs,
                   const std::vector<std::vector<int32_t> > &rows,
                   const std::vector<std::pair<int, int> > &pairs,
                   const std::vector<float> &Din, std::vector<float> &D,
                   Library &L);

// posterior (pair HMM) distances and library
void posteriorLibrary(const Seqs &S, const Params &P, std::vector<float> &D,
                      Library *L,
                      const std::vector<std::pair<int, int> > *cand = NULL);
// k nearest neighbours by the given dense distance matrix
void knnPairs(const std::vector<float> &D, int n, int k,
              std::vector<std::pair<int, int> > &out);

// consistency support distance from a complete library (dense n*n)
void consSupport(const Seqs &S, const Library &L, std::vector<float> &D);

int loadAlnCase(const char *path, const Seqs &S,
                std::vector<std::vector<int32_t> > &rows);
int oracleLibrary(const Seqs &S, const Params &P, const char *refFile,
                  std::vector<float> &D, Library &L);

// deterministic ordering of the library entries
void sortLibrary(Library &L);
void appendLibrary(Library &base, const Library &add);

// candidate pairs in order of increasing distance
void buildLibrary(const Seqs &S, const Params &P, const std::vector<float> &D,
                  bool allPairs, int k, Library &L);
void buildLibraryPairs(const Seqs &S, const Params &P,
                       const std::vector<float> &D,
                       const std::vector<std::pair<int, int> > &pairs,
                       Library &L);

// ---------------------------------------------------------------- pipeline
// returns alignment rows in sequence order (rows[i][c] = residue index or -1)
void progressive(const Seqs &S, const Params &P, const Library &L,
                 const std::vector<int32_t> &left,
                 const std::vector<int32_t> &right,
                 std::vector<std::vector<int32_t> > &rows, int &width);

void refine(const Seqs &S, const Params &P, const Library &L,
            std::vector<int32_t> &left, std::vector<int32_t> &right,
            std::vector<std::vector<int32_t> > &rows, int &width);
