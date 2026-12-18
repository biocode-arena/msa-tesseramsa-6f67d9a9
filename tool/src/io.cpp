// TesseraMSA - substitution matrix, alphabet, FASTA input/output
#include "common.h"

const char AAN[NA] = {'A','R','N','D','C','Q','E','G','H','I',
                      'L','K','M','F','P','S','T','W','Y','V','X'};
float BSf[NA][NA];
int BSi[NA][NA];
float BG[NA];

// BLOSUM62 in ARNDCEQGHILKMFPSTWYV order
static const int B62[20][20] = {
    {4, -1, -2, -2, 0, -1, -1, 0, -2, -1, -1, -1, -1, -2, -1, 1, 0, -3, -2, 0},
    {-1, 5, 0, -2, -3, 1, 0, -2, 0, -3, -2, 2, -1, -3, -2, -1, -1, -3, -2, -3},
    {-2, 0, 6, 1, -3, 0, 0, 0, 1, -3, -3, 0, -2, -3, -2, 1, 0, -4, -2, -3},
    {-2, -2, 1, 6, -3, 0, 2, -1, -1, -3, -4, -1, -3, -3, -1, 0, -1, -4, -3, -3},
    {0, -3, -3, -3, 9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2,
     -1},
    {-1, 1, 0, 0, -3, 5, 2, -2, 0, -3, -2, 1, 0, -3, -1, 0, -1, -2, -1, -2},
    {-1, 0, 0, 2, -4, 2, 5, -2, 0, -3, -3, 1, -2, -3, -1, 0, -1, -3, -2, -2},
    {0, -2, 0, -1, -3, -2, -2, 6, -2, -4, -4, -2, -3, -3, -2, 0, -2, -2, -3,
     -3},
    {-2, 0, 1, -1, -3, 0, 0, -2, 8, -3, -3, -1, -2, -1, -2, -1, -2, -2, 2, -3},
    {-1, -3, -3, -3, -1, -3, -3, -4, -3, 4, 2, -3, 1, 0, -3, -2, -1, -3, -1,
     3},
    {-1, -2, -3, -4, -1, -2, -3, -4, -3, 2, 4, -2, 2, 0, -3, -2, -1, -2, -1,
     1},
    {-1, 2, 0, -1, -3, 1, 1, -2, -1, -3, -2, 5, -1, -3, -1, 0, -1, -3, -2, -2},
    {-1, -1, -2, -3, -1, 0, -2, -3, -2, 1, 2, -1, 5, 0, -2, -1, -1, -1, -1, 1},
    {-2, -3, -3, -3, -2, -3, -3, -3, -1, 0, 0, -3, 0, 6, -4, -2, -2, 1, 3, -1},
    {-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4, 7, -1, -1, -4, -3,
     -2},
    {1, -1, 1, 0, -1, 0, 0, 0, -1, -2, -2, 0, -1, -2, -1, 4, 1, -3, -2, -2},
    {0, -1, 0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1, 1, 5, -2, -2,
     0},
    {-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1, 1, -4, -3, -2, 11, 2,
     -3},
    {-2, -2, -2, -3, -2, -1, -2, -3, 2, -1, -1, -2, -1, 3, -3, -2, -2, 2, 7,
     -1},
    {0, -3, -3, -3, -1, -2, -2, -3, -3, 3, 1, -2, 1, -1, -2, -2, 0, -3, -1, 4},
};

static const float BGF[20] = {0.078794f, 0.055550f, 0.073725f, 0.055556f,
                              0.019992f, 0.047333f, 0.056909f, 0.067470f,
                              0.022121f, 0.051601f, 0.087293f, 0.060565f,
                              0.023232f, 0.043926f, 0.041208f, 0.057362f,
                              0.051042f, 0.012935f, 0.032930f, 0.061938f};

void initScores() {
  for (int i = 0; i < 20; i++)
    for (int j = 0; j < 20; j++) {
      BSi[i][j] = B62[i][j];
      BSf[i][j] = (float)B62[i][j];
    }
  for (int i = 0; i < 20; i++) {
    BSi[i][20] = BSi[20][i] = -1;
    BSf[i][20] = BSf[20][i] = -1.0f;
  }
  BSi[20][20] = 1;
  BSf[20][20] = 1.0f;
  float t = 0;
  for (int i = 0; i < 20; i++) t += BGF[i];
  for (int i = 0; i < 20; i++) BG[i] = BGF[i] / t;
  BG[20] = 0.0f;
}

int encAA(int c) {
  if (c >= 'a' && c <= 'z') c -= 32;
  switch (c) {
    case 'A': return 0;
    case 'R': return 1;
    case 'N': return 2;
    case 'D': return 3;
    case 'C': return 4;
    case 'Q': return 5;
    case 'E': return 6;
    case 'G': return 7;
    case 'H': return 8;
    case 'I': return 9;
    case 'L': return 10;
    case 'K': return 11;
    case 'M': return 12;
    case 'F': return 13;
    case 'P': return 14;
    case 'S': return 15;
    case 'T': return 16;
    case 'W': return 17;
    case 'Y': return 18;
    case 'V': return 19;
    default: return 20;
  }
}

double nowSec() {
  return std::chrono::duration<double>(
             std::chrono::steady_clock::now().time_since_epoch())
      .count();
}

static void die(const char *m) {
  fprintf(stderr, "tessera: %s\n", m);
  exit(2);
}

static bool readLine(FILE *f, std::string &out) {
  out.clear();
  int c;
  bool any = false;
  while ((c = fgetc(f)) != EOF) {
    any = true;
    if (c == '\n') break;
    if (c != '\r') out.push_back((char)c);
  }
  return any;
}

void Seqs::load(const char *path) {
  FILE *f = fopen(path, "r");
  if (!f) die("cannot open input alignment");
  std::string line, name;
  std::vector<uint8_t> buf;
  std::vector<char> bufc;
  bool have = false;
  auto flush = [&]() {
    if (!have) return;
    if (buf.empty()) die("sequence without residues");
    names.push_back(name);
    s.push_back(buf);
    ch.push_back(bufc);
    len.push_back((int)buf.size());
    buf.clear();
    bufc.clear();
    name.clear();
    have = false;
  };
  size_t cap = 1 << 16;
  line.reserve(cap);
  while (readLine(f, line)) {
    if (line.empty()) continue;
    if (line[0] == '>') {
      flush();
      size_t st = 1;
      while (st < line.size() && (line[st] == ' ' || line[st] == '\t')) st++;
      size_t en = st;
      while (en < line.size() && line[en] != ' ' && line[en] != '\t' &&
             line[en] != ',')
        en++;
      name = line.substr(st, en - st);
      if (name.empty()) die("empty sequence name");
      have = true;
    } else {
      if (!have) die("sequence data before first header");
      for (size_t k = 0; k < line.size(); k++) {
        char c = line[k];
        if (c == ' ' || c == '\t') continue;
        // the scorer treats these as gaps, so they are not residues
        if (c == '-' || c == '~' || c == '.' || c == '+' || c == '#') continue;
        bufc.push_back(c);
        buf.push_back((uint8_t)encAA(c));
      }
    }
  }
  flush();
  fclose(f);
  n = (int)names.size();
  if (n == 0) die("no sequences in input");
  w.assign(n, 1.0f);
  for (int i = 0; i < n; i++) {
    maxLen = std::max(maxLen, len[i]);
    totLen += len[i];
  }
}

void writeAln(const char *path, const Seqs &S,
              const std::vector<std::vector<int32_t> > &rows) {
  FILE *f = fopen(path, "w");
  if (!f) die("cannot open output alignment");
  int width = rows.empty() ? 0 : (int)rows[0].size();
  std::string line;
  line.reserve(128);
  for (size_t r = 0; r < rows.size(); r++) {
    fprintf(f, ">%s\n", S.names[r].c_str());
    line.clear();
    for (int c = 0; c < width; c++) {
      int32_t v = rows[r][c];
      {
        char o = S.ch[r][v];
        if (o >= 'a' && o <= 'z') o = (char)(o - 32);
        line.push_back(v < 0 ? '-' : o);
      }
      if (line.size() == 60) {
        fwrite(line.data(), 1, line.size(), f);
        fputc('\n', f);
        line.clear();
      }
    }
    if (!line.empty()) {
      fwrite(line.data(), 1, line.size(), f);
      fputc('\n', f);
    }
  }
  fclose(f);
}


// read an aligned fasta into rows of residue indices matching S (by name)
int loadAln(const char *path, const Seqs &S,
            std::vector<std::vector<int32_t> > &rows) {
  FILE *f = fopen(path, "r");
  if (!f) die("cannot open msa input");
  std::string line, name;
  std::vector<std::string> ids;
  std::vector<std::string> aln;
  std::string cur;
  bool have = false;
  auto store = [&]() {
    if (!have) return;
    ids.push_back(name);
    aln.push_back(cur);
    cur.clear();
    name.clear();
    have = false;
  };
  while (readLine(f, line)) {
    if (line.empty()) continue;
    if (line[0] == '>') {
      store();
      size_t st = 1;
      while (st < line.size() && (line[st] == ' ' || line[st] == '\t')) st++;
      size_t en = st;
      while (en < line.size() && line[en] != ' ' && line[en] != '\t' &&
             line[en] != ',')
        en++;
      name = line.substr(st, en - st);
      have = true;
    } else if (have) {
      cur += line;
    }
  }
  store();
  fclose(f);
  if (ids.size() != (size_t)S.n) return 1;
  int width = (int)aln[0].size();
  for (size_t i = 0; i < aln.size(); i++)
    if ((int)aln[i].size() != width) return 2;
  rows.assign(S.n, std::vector<int32_t>());
  for (size_t i = 0; i < ids.size(); i++) {
    int k = -1;
    for (int j = 0; j < S.n; j++)
      if (S.names[j] == ids[i]) { k = j; break; }
    if (k < 0) return 3;
    std::vector<int32_t> r(width, -1);
    int p = 0;
    for (int c = 0; c < width; c++) {
      char ch = aln[i][c];
      if (ch == '-' || ch == '.' || ch == '~' || ch == '+' || ch == '#')
        continue;
      if (p >= S.len[k]) return 4;
      r[c] = p++;
    }
    if (p != S.len[k]) return 5;
    rows[k].swap(r);
  }
  return 0;
}

int loadAlnCase(const char *path, const Seqs &S,
                std::vector<std::vector<int32_t> > &rows) {
  return loadAln(path, S, rows);
}
