// Ortholoom: orthogroup inference from a tar archive of proteomes.
//
// Pipeline (all implemented in this file):
//   1. read the flat tar archive and the FASTA members (one proteome per member)
//   2. homology search: all-vs-all striped Smith-Waterman (BLOSUM62, affine gaps)
//      either exhaustively (small inputs) or on candidates from a spaced-seed
//      k-mer prefilter on a reduced alphabet followed by ungapped diagonal scoring
//   3. similarity normalisation by self-alignment scores
//   4. orthology graph: reciprocal near-best hits between species define a
//      per-gene divergence threshold; hits above the thresholds of both genes
//      (orthologs, co-orthologs and in-paralogs younger than the root) are edges
//   5. Markov clustering (MCL) of each connected component
//   6. fusion check: clusters with duplicates in several species that are not
//      duplication-rich are re-clustered (likely fused paralogous families)
//   7. lineage-restricted merge: clusters made only of genes from
//      duplication-rich species (e.g. faster-evolving post-WGD ohnologs) join
//      the cluster they are most similar to, if about as similar as its members;
//      skipped when no outgroup species without frequent duplicates exists
//   8. output: group_id <TAB> protein_id for every protein exactly once
//
// Determinism: every parallel stage writes results into per-item slots that
// are merged in a fixed order; all tie-breaks use protein indices. The output
// does not depend on the number of threads actually started.

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdarg>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <map>
#include <numeric>
#include <string>
#include <thread>
#include <utility>
#include <vector>
#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>
#define OL_X86 1
#else
#define OL_X86 0
#endif
#if defined(__GLIBC__) || defined(__linux__)
#include <malloc.h>
#endif

using namespace std;

// ------------------------------------------------------------------ logging
static double g_t0 = 0.0;
static double now_s() {
  return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count();
}
static bool g_verbose = true;
static void logmsg(const char* fmt, ...) {
  if (!g_verbose) return;
  va_list ap;
  va_start(ap, fmt);
  fprintf(stderr, "[ortholoom %8.2fs] ", now_s() - g_t0);
  vfprintf(stderr, fmt, ap);
  fprintf(stderr, "\n");
  va_end(ap);
}
[[noreturn]] static void die(const char* fmt, ...) {
  va_list ap;
  va_start(ap, fmt);
  fprintf(stderr, "ortholoom error: ");
  vfprintf(stderr, fmt, ap);
  fprintf(stderr, "\n");
  va_end(ap);
  exit(1);
}

// --------------------------------------------------------------- parameters
struct Params {
  int threads = 1;
  double evalue = 1e-3;     // E-value cutoff for a hit (database = all residues)
  double tol = 0.9;         // near-best tolerance for reciprocal near-best hits
  double thrScale = 1.0;    // scale of the per-gene threshold (min RBNH similarity)
  int edgeMode = 1;         // 0: RBNH only, 1: hits above both genes' thresholds, 2: either
  int cluster = 1;          // 0: connected components, 1: MCL
  double inflation = 1.5;   // MCL inflation
  int weightMode = 1;       // 0: self-normalised similarity, 1: species-pair normalised
  double bruteCells = -1;   // exhaustive search if total DP cells below this (-1: automatic)
  int forcePrefilter = 0;   // 1: always use the k-mer prefilter
  int maxCand = 400;        // max candidates per query after prefilter
  int minUngapped = -1;     // min ungapped diagonal raw score for a candidate (-1: 22 at seed weight 5, else 32)
  int band = 3;             // seed hits within +-band diagonals count as a double hit
  int seedWeight = 0;       // 0: automatic (5..8)
  double targetHits = 300000; // bound on expected random seed hits per query (both shapes)
  double bruteSeconds = 20; // exhaustive search if its estimated time is below this
  int gapOpen = 11, gapExt = 1;
  int simd = -1;            // -1 auto, 0 scalar, 1 sse2, 2 avx2
  int noRbnhMode = 1;       // threshold for genes without RBNH: 1 = best hit similarity
  int merge = 1;            // absorb lineage-restricted subclusters into their best cluster
  double mergeMargin = 2.0; // best target cluster must beat the runner-up by this factor
  double mergeRatio = 0.5;  // min (similarity to target) / (target's internal median similarity)
  double mergeMinDup = 0.03; // min duplication propensity of every species in the absorbed cluster
  double mergeRelDup = 0.25; // ... and at least this fraction of the highest propensity
  int mergeOutgroup = 1;     // merge only if some well-represented species is NOT duplication-rich
  int logMerges = 0;         // log every merge decision (diagnostics)
  int split = 1;             // re-cluster clusters with duplicates in non-duplication-rich species
  int splitMinExcess = 2;    // ... when at least this many such species carry 2+ copies
  int mergeSubset = 0;       // 1: absorbed species set must be a strict subset; 0: only fewer species
  string dump;              // optional: dump hits to this path
};
static Params P;

// ------------------------------------------------------------ amino acids
// Residue codes 0..19 = ARNDCQEGHILKMFPSTWYV, 20 = X / unknown.
static const char* AA = "ARNDCQEGHILKMFPSTWYV";
static uint8_t aa_code[256];
static const int8_t BLOSUM62_20[20][20] = {
    // A   R   N   D   C   Q   E   G   H   I   L   K   M   F   P   S   T   W   Y   V
    {4, -1, -2, -2, 0, -1, -1, 0, -2, -1, -1, -1, -1, -2, -1, 1, 0, -3, -2, 0},
    {-1, 5, 0, -2, -3, 1, 0, -2, 0, -3, -2, 2, -1, -3, -2, -1, -1, -3, -2, -3},
    {-2, 0, 6, 1, -3, 0, 0, 0, 1, -3, -3, 0, -2, -3, -2, 1, 0, -4, -2, -3},
    {-2, -2, 1, 6, -3, 0, 2, -1, -1, -3, -4, -1, -3, -3, -1, 0, -1, -4, -3, -3},
    {0, -3, -3, -3, 9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1},
    {-1, 1, 0, 0, -3, 5, 2, -2, 0, -3, -2, 1, 0, -3, -1, 0, -1, -2, -1, -2},
    {-1, 0, 0, 2, -4, 2, 5, -2, 0, -3, -3, 1, -2, -3, -1, 0, -1, -3, -2, -2},
    {0, -2, 0, -1, -3, -2, -2, 6, -2, -4, -4, -2, -3, -3, -2, 0, -2, -2, -3, -3},
    {-2, 0, 1, -1, -3, 0, 0, -2, 8, -3, -3, -1, -2, -1, -2, -1, -2, -2, 2, -3},
    {-1, -3, -3, -3, -1, -3, -3, -4, -3, 4, 2, -3, 1, 0, -3, -2, -1, -3, -1, 3},
    {-1, -2, -3, -4, -1, -2, -3, -4, -3, 2, 4, -2, 2, 0, -3, -2, -1, -2, -1, 1},
    {-1, 2, 0, -1, -3, 1, 1, -2, -1, -3, -2, 5, -1, -3, -1, 0, -1, -3, -2, -2},
    {-1, -1, -2, -3, -1, 0, -2, -3, -2, 1, 2, -1, 5, 0, -2, -1, -1, -1, -1, 1},
    {-2, -3, -3, -3, -2, -3, -3, -3, -1, 0, 0, -3, 0, 6, -4, -2, -2, 1, 3, -1},
    {-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4, 7, -1, -1, -4, -3, -2},
    {1, -1, 1, 0, -1, 0, 0, 0, -1, -2, -2, 0, -1, -2, -1, 4, 1, -3, -2, -2},
    {0, -1, 0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1, 1, 5, -2, -2, 0},
    {-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1, 1, -4, -3, -2, 11, 2, -3},
    {-2, -2, -2, -3, -2, -1, -2, -3, 2, -1, -1, -2, -1, 3, -3, -2, -2, 2, 7, -1},
    {0, -3, -3, -3, -1, -2, -2, -3, -3, 3, 1, -2, 1, -1, -2, -2, 0, -3, -1, 4}};
static int8_t SM[21][21];  // with X row/column = -1

// Reduced alphabet for seeds (10 groups): LVIM C A G ST P FYW EDNQ KR H
static uint8_t red_code[21];

static void init_tables() {
  memset(aa_code, 20, sizeof(aa_code));
  for (int i = 0; i < 20; i++) {
    aa_code[(unsigned char)AA[i]] = (uint8_t)i;
    aa_code[(unsigned char)tolower(AA[i])] = (uint8_t)i;
  }
  auto alias = [](char c, char to) {
    aa_code[(unsigned char)c] = aa_code[(unsigned char)to];
    aa_code[(unsigned char)tolower(c)] = aa_code[(unsigned char)to];
  };
  alias('B', 'D');
  alias('Z', 'E');
  alias('J', 'L');
  alias('U', 'C');
  alias('O', 'K');
  for (int a = 0; a < 21; a++)
    for (int b = 0; b < 21; b++) SM[a][b] = (a < 20 && b < 20) ? BLOSUM62_20[a][b] : -1;
  const char* groups[10] = {"LVIM", "C", "A", "G", "ST", "P", "FYW", "EDNQ", "KR", "H"};
  for (int i = 0; i < 21; i++) red_code[i] = 255;
  for (int g = 0; g < 10; g++)
    for (const char* c = groups[g]; *c; c++) red_code[aa_code[(unsigned char)*c]] = (uint8_t)g;
}

// ------------------------------------------------------------- input data
static vector<string> sp_name;
static vector<string> prot_id;
static vector<int> prot_sp;
static vector<size_t> prot_off;
static vector<int> prot_len;
static vector<uint8_t> residues;
static int NP = 0, NS = 0;
static double total_res = 0;

static bool read_whole(const string& path, string& out) {
  FILE* f = fopen(path.c_str(), "rb");
  if (!f) return false;
  out.clear();
  char buf[1 << 16];
  size_t n;
  while ((n = fread(buf, 1, sizeof(buf), f)) > 0) out.append(buf, n);
  fclose(f);
  return true;
}

static uint64_t parse_octal(const char* p, int n) {
  if ((unsigned char)p[0] & 0x80) {  // base-256 encoding
    uint64_t v = (unsigned char)p[0] & 0x7f;
    for (int i = 1; i < n; i++) v = (v << 8) | (unsigned char)p[i];
    return v;
  }
  uint64_t v = 0;
  int i = 0;
  while (i < n && (p[i] == ' ' || p[i] == '\0')) i++;
  for (; i < n && p[i] >= '0' && p[i] <= '7'; i++) v = v * 8 + (uint64_t)(p[i] - '0');
  return v;
}

struct Member {
  string name;
  size_t off, size;
};

static vector<Member> parse_tar(const string& buf) {
  vector<Member> out;
  size_t pos = 0;
  string longname;
  while (pos + 512 <= buf.size()) {
    const char* h = buf.data() + pos;
    bool zero = true;
    for (int i = 0; i < 512; i++)
      if (h[i]) {
        zero = false;
        break;
      }
    if (zero) break;
    string name(h, strnlen(h, 100));
    if (memcmp(h + 257, "ustar", 5) == 0) {
      string prefix(h + 345, strnlen(h + 345, 155));
      if (!prefix.empty()) name = prefix + "/" + name;
    }
    uint64_t size = parse_octal(h + 124, 12);
    char type = h[156];
    size_t data = pos + 512;
    if (data + size > buf.size()) die("truncated tar member %s", name.c_str());
    if (type == 'L') {
      longname.assign(buf.data() + data, strnlen(buf.data() + data, size));
    } else if (type == '0' || type == '\0' || type == '7') {
      if (!longname.empty()) {
        name = longname;
        longname.clear();
      }
      out.push_back({name, data, (size_t)size});
    } else {
      longname.clear();
    }
    pos = data + ((size + 511) / 512) * 512;
  }
  return out;
}

static void load_input(const string& tarpath) {
  string buf;
  if (!read_whole(tarpath, buf)) die("cannot read %s", tarpath.c_str());
  vector<Member> mem = parse_tar(buf);
  vector<Member> faa;
  for (auto& m : mem) {
    string base = m.name.substr(m.name.find_last_of('/') == string::npos ? 0 : m.name.find_last_of('/') + 1);
    if (base.empty() || base[0] == '.') continue;
    faa.push_back(m);
  }
  if (faa.empty()) die("no proteome members in archive");
  sort(faa.begin(), faa.end(), [](const Member& a, const Member& b) { return a.name < b.name; });
  for (auto& m : faa) {
    int s = (int)sp_name.size();
    sp_name.push_back(m.name);
    const char* p = buf.data() + m.off;
    const char* end = p + m.size;
    bool in_rec = false;
    while (p < end) {
      const char* nl = (const char*)memchr(p, '\n', end - p);
      const char* le = nl ? nl : end;
      if (p < le && *p == '>') {
        const char* q = p + 1;
        while (q < le && (*q == ' ' || *q == '\t')) q++;
        const char* qe = q;
        while (qe < le && !isspace((unsigned char)*qe)) qe++;
        if (qe > q) {
          prot_id.emplace_back(q, qe - q);
          prot_sp.push_back(s);
          prot_off.push_back(residues.size());
          prot_len.push_back(0);
          in_rec = true;
        } else {
          in_rec = false;
        }
      } else if (in_rec) {
        for (const char* c = p; c < le; c++) {
          unsigned char ch = (unsigned char)*c;
          if (isalpha(ch)) {
            residues.push_back(aa_code[ch]);
            prot_len.back()++;
          }
        }
      }
      p = le + 1;
    }
  }
  NP = (int)prot_id.size();
  NS = (int)sp_name.size();
  residues.resize(residues.size() + 64, 20);  // padding for safe reads
  total_res = 0;
  for (int i = 0; i < NP; i++) total_res += prot_len[i];
}

// ------------------------------------------------- Smith-Waterman kernels
// Striped (Farrar 2007) local alignment, score only, 16-bit saturating lanes.
// gapO = cost of the first gap residue (open+extend), gapE = extension cost.

static void build_profile16(const uint8_t* q, int qlen, int lanes, int16_t* out) {
  int segLen = (qlen + lanes - 1) / lanes;
  for (int a = 0; a < 21; a++) {
    int16_t* d = out + (size_t)a * segLen * lanes;
    for (int i = 0; i < segLen; i++)
      for (int k = 0; k < lanes; k++) {
        int pos = i + k * segLen;
        d[i * lanes + k] = pos < qlen ? SM[a][q[pos]] : (int16_t)-64;
      }
  }
}

#if OL_X86
static int sw_sse2(const int16_t* prof, int qlen, const uint8_t* t, int tlen, int gapO, int gapE,
                   __m128i* buf) {
  const int segLen = (qlen + 7) / 8;
  const __m128i* PV = (const __m128i*)prof;
  __m128i* pvHStore = buf;
  __m128i* pvHLoad = buf + segLen;
  __m128i* pvE = buf + 2 * segLen;
  const __m128i vZero = _mm_setzero_si128();
  const __m128i vGapO = _mm_set1_epi16((short)gapO);
  const __m128i vGapE = _mm_set1_epi16((short)gapE);
  const __m128i vNegLane0 = _mm_set_epi16(0, 0, 0, 0, 0, 0, 0, (short)-32768);
  __m128i vMax = vZero;
  for (int i = 0; i < segLen; i++) {
    pvHStore[i] = vZero;
    pvE[i] = vZero;
  }
  for (int j = 0; j < tlen; j++) {
    __m128i vF = vZero;
    __m128i vH = _mm_slli_si128(pvHStore[segLen - 1], 2);
    const __m128i* vP = PV + (size_t)t[j] * segLen;
    __m128i* tmp = pvHLoad;
    pvHLoad = pvHStore;
    pvHStore = tmp;
    for (int i = 0; i < segLen; i++) {
      vH = _mm_adds_epi16(vH, vP[i]);
      __m128i vE = pvE[i];
      vH = _mm_max_epi16(vH, vE);
      vH = _mm_max_epi16(vH, vF);
      vH = _mm_max_epi16(vH, vZero);
      vMax = _mm_max_epi16(vMax, vH);
      pvHStore[i] = vH;
      __m128i vHo = _mm_subs_epi16(vH, vGapO);
      vE = _mm_subs_epi16(vE, vGapE);
      pvE[i] = _mm_max_epi16(vE, vHo);
      vF = _mm_subs_epi16(vF, vGapE);
      vF = _mm_max_epi16(vF, vHo);
      vH = pvHLoad[i];
    }
    // lazy-F: propagate vertical gaps across lane boundaries; lane 0 gets -inf.
    // F values <= 0 can never raise H (H >= 0), so the loop stops once F <= max(H - gapO, 0).
    vF = _mm_or_si128(_mm_slli_si128(vF, 2), vNegLane0);
    int i = 0;
    while (_mm_movemask_epi8(
        _mm_cmpgt_epi16(vF, _mm_max_epi16(_mm_subs_epi16(pvHStore[i], vGapO), vZero)))) {
      __m128i vH2 = _mm_max_epi16(pvHStore[i], vF);
      pvHStore[i] = vH2;
      vMax = _mm_max_epi16(vMax, vH2);
      __m128i vHo = _mm_subs_epi16(vH2, vGapO);
      pvE[i] = _mm_max_epi16(pvE[i], vHo);
      vF = _mm_subs_epi16(vF, vGapE);
      if (++i >= segLen) {
        vF = _mm_or_si128(_mm_slli_si128(vF, 2), vNegLane0);
        i = 0;
      }
    }
  }
  alignas(16) int16_t m[8];
  _mm_store_si128((__m128i*)m, vMax);
  int best = 0;
  for (int k = 0; k < 8; k++) best = max(best, (int)m[k]);
  return best;
}

__attribute__((target("avx2"))) static inline __m256i shl1_epi16_avx2(__m256i v) {
  __m256i t = _mm256_permute2x128_si256(v, v, 0x08);
  return _mm256_alignr_epi8(v, t, 14);
}

__attribute__((target("avx2"))) static int sw_avx2(const int16_t* prof, int qlen, const uint8_t* t,
                                                   int tlen, int gapO, int gapE, __m256i* buf) {
  const int segLen = (qlen + 15) / 16;
  const __m256i* PV = (const __m256i*)prof;
  __m256i* pvHStore = buf;
  __m256i* pvHLoad = buf + segLen;
  __m256i* pvE = buf + 2 * segLen;
  const __m256i vZero = _mm256_setzero_si256();
  const __m256i vGapO = _mm256_set1_epi16((short)gapO);
  const __m256i vGapE = _mm256_set1_epi16((short)gapE);
  const __m256i vNegLane0 =
      _mm256_set_epi16(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, (short)-32768);
  __m256i vMax = vZero;
  for (int i = 0; i < segLen; i++) {
    pvHStore[i] = vZero;
    pvE[i] = vZero;
  }
  for (int j = 0; j < tlen; j++) {
    __m256i vF = vZero;
    __m256i vH = shl1_epi16_avx2(pvHStore[segLen - 1]);
    const __m256i* vP = PV + (size_t)t[j] * segLen;
    __m256i* tmp = pvHLoad;
    pvHLoad = pvHStore;
    pvHStore = tmp;
    for (int i = 0; i < segLen; i++) {
      vH = _mm256_adds_epi16(vH, vP[i]);
      __m256i vE = pvE[i];
      vH = _mm256_max_epi16(vH, vE);
      vH = _mm256_max_epi16(vH, vF);
      vH = _mm256_max_epi16(vH, vZero);
      vMax = _mm256_max_epi16(vMax, vH);
      pvHStore[i] = vH;
      __m256i vHo = _mm256_subs_epi16(vH, vGapO);
      vE = _mm256_subs_epi16(vE, vGapE);
      pvE[i] = _mm256_max_epi16(vE, vHo);
      vF = _mm256_subs_epi16(vF, vGapE);
      vF = _mm256_max_epi16(vF, vHo);
      vH = pvHLoad[i];
    }
    vF = _mm256_or_si256(shl1_epi16_avx2(vF), vNegLane0);
    int i = 0;
    while (_mm256_movemask_epi8(_mm256_cmpgt_epi16(
        vF, _mm256_max_epi16(_mm256_subs_epi16(pvHStore[i], vGapO), vZero)))) {
      __m256i vH2 = _mm256_max_epi16(pvHStore[i], vF);
      pvHStore[i] = vH2;
      vMax = _mm256_max_epi16(vMax, vH2);
      __m256i vHo = _mm256_subs_epi16(vH2, vGapO);
      pvE[i] = _mm256_max_epi16(pvE[i], vHo);
      vF = _mm256_subs_epi16(vF, vGapE);
      if (++i >= segLen) {
        vF = _mm256_or_si256(shl1_epi16_avx2(vF), vNegLane0);
        i = 0;
      }
    }
  }
  alignas(32) int16_t m[16];
  _mm256_store_si256((__m256i*)m, vMax);
  int best = 0;
  for (int k = 0; k < 16; k++) best = max(best, (int)m[k]);
  return best;
}

#endif  // OL_X86

// Scalar Gotoh local alignment with 32-bit scores (reference / overflow fallback).
static int sw_scalar(const uint8_t* q, int ql, const uint8_t* t, int tl, int gapO, int gapE,
                     vector<int>& H, vector<int>& E) {
  const int NEG = -(1 << 28);
  H.assign(ql + 1, 0);
  E.assign(ql + 1, NEG);
  int best = 0;
  for (int j = 0; j < tl; j++) {
    int Hdiag = 0, F = NEG, Hup = 0;
    const int8_t* row = SM[t[j]];
    for (int i = 1; i <= ql; i++) {
      int e = max(E[i] - gapE, H[i] - gapO);
      E[i] = e;
      F = max(F - gapE, Hup - gapO);
      int h = Hdiag + row[q[i - 1]];
      if (e > h) h = e;
      if (F > h) h = F;
      if (h < 0) h = 0;
      Hdiag = H[i];
      H[i] = h;
      Hup = h;
      if (h > best) best = h;
    }
  }
  return best;
}

struct Aligner {
  int mode;  // 0 scalar, 1 sse2, 2 avx2
  int lanes;
  int16_t* prof = nullptr;
  void* dp = nullptr;
  size_t profCap = 0, dpCap = 0;
  const uint8_t* q = nullptr;
  int qlen = 0;
  vector<int> H, E;
  explicit Aligner(int m) : mode(m), lanes(m == 2 ? 16 : 8) {}
  ~Aligner() {
    free(prof);
    free(dp);
  }
  void set_query(const uint8_t* qs, int ql) {
    q = qs;
    qlen = ql;
    if (mode == 0 || ql == 0) return;
    int segLen = (ql + lanes - 1) / lanes;
    size_t need = (size_t)21 * segLen * lanes * sizeof(int16_t);
    if (need > profCap) {
      free(prof);
      profCap = need + 4096;
      prof = (int16_t*)aligned_alloc(64, (profCap + 63) / 64 * 64);
    }
    size_t dneed = (size_t)3 * segLen * lanes * sizeof(int16_t);
    if (dneed > dpCap) {
      free(dp);
      dpCap = dneed + 4096;
      dp = aligned_alloc(64, (dpCap + 63) / 64 * 64);
    }
    build_profile16(qs, ql, lanes, prof);
  }
  int score(const uint8_t* t, int tl) {
    if (qlen == 0 || tl == 0) return 0;
    int s;
#if OL_X86
    if (mode == 2)
      s = sw_avx2(prof, qlen, t, tl, P.gapOpen + P.gapExt, P.gapExt, (__m256i*)dp);
    else if (mode == 1)
      s = sw_sse2(prof, qlen, t, tl, P.gapOpen + P.gapExt, P.gapExt, (__m128i*)dp);
    else
      return sw_scalar(q, qlen, t, tl, P.gapOpen + P.gapExt, P.gapExt, H, E);
#else
    return sw_scalar(q, qlen, t, tl, P.gapOpen + P.gapExt, P.gapExt, H, E);
#endif
    if (s >= 32000) s = sw_scalar(q, qlen, t, tl, P.gapOpen + P.gapExt, P.gapExt, H, E);
    return s;
  }
};

static const double KA_LAMBDA = 0.267, KA_K = 0.041;  // BLOSUM62, gap 11/1 (gapped)
static inline double raw_to_bits(int s) { return (KA_LAMBDA * s - log(KA_K)) / log(2.0); }

// ------------------------------------------------------------- threading
static void parallel_for(int n, int threads, const function<void(int, int)>& fn) {
  // fn(item, thread_id); dynamic scheduling, results must be stored per item, so the
  // output does not depend on which thread runs which item. The calling thread works
  // too; if a helper thread cannot be created (e.g. under a tight virtual-memory
  // limit), the remaining threads simply take over its share.
  atomic<int> next(0);
  auto worker = [&](int tid) {
    while (true) {
      int i = next.fetch_add(1);
      if (i >= n) break;
      fn(i, tid);
    }
  };
  if (threads <= 1 || n <= 1) {
    worker(0);
    return;
  }
  vector<thread> th;
  for (int t = 1; t < threads; t++) {
    try {
      th.emplace_back(worker, t);
    } catch (const std::exception&) {
      break;
    }
  }
  worker(0);
  for (auto& t : th) t.join();
}

// ----------------------------------------------------------- k-mer prefilter
// Two spaced seed shapes over a 10-letter reduced alphabet. The seed weight
// (5..8) is the smallest one for which the expected number of random seed
// matches per query, estimated from the reduced-alphabet composition of the
// input, stays below P.targetHits. Code spaces above 2^24 (weight 8) are
// hashed into 2^24 buckets.
struct Shape {
  int w, span;
  int off[8];
};
static int SEED_W = 5;
static vector<Shape> SHAPES;
static int NCODES = 100000;
static bool SEED_HASH = false;

static void choose_seed() {
  vector<double> freq(10, 0.0);
  double n = 0;
  for (int p = 0; p < NP; p++) {
    const uint8_t* s = residues.data() + prot_off[p];
    for (int i = 0; i < prot_len[p]; i++)
      if (red_code[s[i]] != 255) {
        freq[red_code[s[i]]] += 1;
        n += 1;
      }
  }
  double f2 = 0;
  for (double f : freq) f2 += n > 0 ? (f / n) * (f / n) : 0.0;
  double lavg = NP > 0 ? total_res / NP : 0;
  const int nshape = 2;
  int w = 5;
  if (P.seedWeight >= 5 && P.seedWeight <= 8) {
    w = P.seedWeight;
  } else {
    while (w < 8 && nshape * lavg * total_res * pow(f2, w) > P.targetHits) w++;
  }
  // two shapes per weight (offsets of the matching positions)
  static const Shape table[4][2] = {
      {{5, 7, {0, 1, 3, 4, 6}}, {5, 8, {0, 2, 3, 6, 7}}},                        // 1101101, 10110011
      {{6, 8, {0, 1, 2, 4, 6, 7}}, {6, 10, {0, 1, 4, 6, 8, 9}}},                 // 11101011, 1100101011
      {{7, 9, {0, 1, 2, 4, 5, 7, 8}}, {7, 11, {0, 1, 3, 6, 7, 9, 10}}},          // 111011011, 11010011011
      {{8, 11, {0, 1, 2, 4, 5, 7, 9, 10}}, {8, 12, {0, 2, 3, 5, 8, 9, 10, 11}}}  // 11101101011, 101101001111
  };
  SEED_W = w;
  SHAPES.assign(table[w - 5], table[w - 5] + nshape);
  if (P.minUngapped < 0) P.minUngapped = w == 5 ? 22 : 32;
  long long codes = 1;
  for (int i = 0; i < w; i++) codes *= 10;
  SEED_HASH = codes > (1LL << 24);
  NCODES = SEED_HASH ? (1 << 24) : (int)codes;
  logmsg("seed weight %d x %d shapes (match prob %.3f per residue pair, %.3g expected random seed hits "
         "per query), ungapped cutoff %d",
         w, nshape, f2, nshape * lavg * total_res * pow(f2, w), P.minUngapped);
}

struct SeedIndex {
  Shape sh;
  vector<uint32_t> start;  // NCODES+1
  vector<uint32_t> prot;
  vector<uint16_t> pos;
  vector<uint8_t> skip;  // over-represented codes
};

static inline int seed_code(const Shape& sh, const uint8_t* s) {
  long long c = 0;
  for (int m = 0; m < sh.w; m++) {
    uint8_t r = red_code[s[sh.off[m]]];
    if (r == 255) return -1;
    c = c * 10 + r;
  }
  if (SEED_HASH) return (int)(((unsigned long long)c * 0x9E3779B97F4A7C15ULL) >> 40);
  return (int)c;
}

static void build_index(SeedIndex& ix, const Shape& sh) {
  ix.sh = sh;
  ix.start.assign((size_t)NCODES + 1, 0);
  vector<uint32_t> cnt(NCODES, 0);
  for (int p = 0; p < NP; p++) {
    const uint8_t* s = residues.data() + prot_off[p];
    int L = min(prot_len[p], 65535);
    for (int i = 0; i + sh.span <= L; i++) {
      int c = seed_code(sh, s + i);
      if (c >= 0) cnt[c]++;
    }
  }
  double tot = 0;
  for (int c = 0; c < NCODES; c++) tot += cnt[c];
  double mean = tot / NCODES;
  uint32_t cap = (uint32_t)max(200.0, 60.0 * mean);
  ix.skip.assign(NCODES, 0);
  size_t kept = 0, skipped = 0;
  for (int c = 0; c < NCODES; c++) {
    if (cnt[c] > cap) {
      ix.skip[c] = 1;
      skipped += cnt[c];
      cnt[c] = 0;
    } else {
      kept += cnt[c];
    }
  }
  for (int c = 0; c < NCODES; c++) ix.start[c + 1] = ix.start[c] + cnt[c];
  ix.prot.resize(kept);
  ix.pos.resize(kept);
  vector<uint32_t> fill(ix.start.begin(), ix.start.end() - 1);
  for (int p = 0; p < NP; p++) {
    const uint8_t* s = residues.data() + prot_off[p];
    int L = min(prot_len[p], 65535);
    for (int i = 0; i + sh.span <= L; i++) {
      int c = seed_code(sh, s + i);
      if (c >= 0 && !ix.skip[c]) {
        uint32_t k = fill[c]++;
        ix.prot[k] = (uint32_t)p;
        ix.pos[k] = (uint16_t)i;
      }
    }
  }
  logmsg("seed index: %zu entries kept, %zu in skipped over-represented seeds (cap %u)", kept, skipped,
         cap);
}

static int ungapped_diag(int a, int b, int diag) {
  // diag = i - j (query position minus target position)
  const uint8_t* q = residues.data() + prot_off[a];
  const uint8_t* t = residues.data() + prot_off[b];
  int La = prot_len[a], Lb = prot_len[b];
  int i0 = max(0, diag), i1 = min(La, Lb + diag);
  int best = 0, cur = 0;
  for (int i = i0; i < i1; i++) {
    cur += SM[q[i]][t[i - diag]];
    if (cur < 0) cur = 0;
    if (cur > best) best = cur;
  }
  return best;
}

static void prefilter_candidates(const vector<SeedIndex>& idx, vector<vector<int>>& pairsOf) {
  vector<vector<int>> cand(NP);
  vector<vector<uint64_t>> keysT(P.threads);
  vector<vector<int32_t>> lastT(P.threads);
  vector<vector<uint8_t>> flagT(P.threads);
  vector<vector<int>> touchT(P.threads);
  parallel_for(NP, P.threads, [&](int a, int tid) {
    vector<uint64_t>& keys = keysT[tid];
    vector<int32_t>& last = lastT[tid];  // two most recent diagonals per target
    vector<uint8_t>& flag = flagT[tid];
    vector<int>& touched = touchT[tid];
    if (flag.size() != (size_t)NP) {
      last.assign((size_t)2 * NP, INT32_MIN);
      flag.assign(NP, 0);
    }
    keys.clear();
    touched.clear();
    const uint8_t* s = residues.data() + prot_off[a];
    int L = min(prot_len[a], 65535);
    // pass 1 (two-hit test, query-position order, both shapes interleaved): a
    // target is flagged when a seed hit falls within +-band diagonals of one of
    // the two previous seed hits seen for that target
    for (int i = 0; i < L; i++)
      for (const SeedIndex& ix : idx) {
        if (i + ix.sh.span > L) continue;
        int c = seed_code(ix.sh, s + i);
        if (c < 0 || ix.skip[c]) continue;
        for (uint32_t k = ix.start[c]; k < ix.start[c + 1]; k++) {
          uint32_t b = ix.prot[k];
          int32_t d = i - (int)ix.pos[k];
          int32_t* ld = &last[(size_t)2 * b];
          if (ld[0] == INT32_MIN) {
            touched.push_back((int)b);
          } else if (abs(d - ld[0]) <= P.band || (ld[1] != INT32_MIN && abs(d - ld[1]) <= P.band)) {
            flag[b] = 1;
          }
          ld[1] = ld[0];
          ld[0] = d;
        }
      }
    // pass 2: (target, diagonal) keys of flagged targets only
    for (const SeedIndex& ix : idx)
      for (int i = 0; i + ix.sh.span <= L; i++) {
        int c = seed_code(ix.sh, s + i);
        if (c < 0 || ix.skip[c]) continue;
        for (uint32_t k = ix.start[c]; k < ix.start[c + 1]; k++) {
          uint32_t b = ix.prot[k];
          if ((int)b == a || !flag[b]) continue;
          uint32_t diag = (uint32_t)(i - (int)ix.pos[k] + 65536);
          keys.push_back(((uint64_t)b << 17) | diag);
        }
      }
    for (int b : touched) {
      last[(size_t)2 * b] = last[(size_t)2 * b + 1] = INT32_MIN;
      flag[b] = 0;
    }
    sort(keys.begin(), keys.end());
    vector<pair<int, int>> sc;  // (-score, b)
    size_t n = keys.size(), x = 0;
    while (x < n) {
      uint32_t b = (uint32_t)(keys[x] >> 17);
      size_t y = x;
      while (y < n && (uint32_t)(keys[y] >> 17) == b) y++;
      // keys[x..y) are this target's seed hits sorted by diagonal
      int bestRun = 0, bestDiag = 0, bestBand = 0;
      size_t lo = x;
      for (size_t z = x; z < y;) {
        size_t w = z;
        while (w < y && keys[w] == keys[z]) w++;
        int run = (int)(w - z);
        if (run > bestRun) {
          bestRun = run;
          bestDiag = (int)(keys[z] & 0x1FFFF) - 65536;
        }
        z = w;
      }
      for (size_t z = x; z < y; z++) {  // hits within a band of +-P.band diagonals
        while ((keys[z] & 0x1FFFF) - (keys[lo] & 0x1FFFF) > (uint64_t)(2 * P.band)) lo++;
        bestBand = max(bestBand, (int)(z - lo + 1));
      }
      if (bestRun >= 2 || bestBand >= 2) {
        int u = ungapped_diag(a, (int)b, bestDiag);
        if (u >= P.minUngapped) sc.push_back({-u, (int)b});
      }
      x = y;
    }
    sort(sc.begin(), sc.end());
    if ((int)sc.size() > P.maxCand) sc.resize(P.maxCand);
    vector<int>& out = cand[a];
    out.reserve(sc.size());
    for (auto& pr : sc) out.push_back(pr.second);
  });
  pairsOf.assign(NP, {});
  for (int a = 0; a < NP; a++)
    for (int b : cand[a]) {
      int lo = min(a, b), hi = max(a, b);
      pairsOf[lo].push_back(hi);
    }
  size_t tot = 0;
  for (int a = 0; a < NP; a++) {
    auto& v = pairsOf[a];
    sort(v.begin(), v.end());
    v.erase(unique(v.begin(), v.end()), v.end());
    tot += v.size();
  }
  logmsg("prefilter: %zu candidate pairs", tot);
}

// -------------------------------------------------------------- search
struct Hit {
  int t;
  float bits;
};

static int pick_simd() {
#if OL_X86
  if (P.simd >= 0) return min(P.simd, 2);
  __builtin_cpu_init();
  if (__builtin_cpu_supports("avx2")) return 2;
  return 1;
#else
  return 0;  // portable scalar kernel on non-x86 hosts
#endif
}

static vector<double> self_bits;

static void run_search(vector<vector<Hit>>& hitsOf) {
  int simd = pick_simd();
  logmsg("alignment kernel: %s", simd == 2 ? "avx2" : simd == 1 ? "sse2" : "scalar");
  self_bits.assign(NP, 0.0);
  {
    vector<Aligner*> al(P.threads);
    for (int t = 0; t < P.threads; t++) al[t] = new Aligner(simd);
    parallel_for(NP, P.threads, [&](int a, int tid) {
      const uint8_t* s = residues.data() + prot_off[a];
      al[tid]->set_query(s, prot_len[a]);
      int sc = al[tid]->score(s, prot_len[a]);
      self_bits[a] = max(1.0, raw_to_bits(sc));
    });
    for (auto* x : al) delete x;
  }
  double cells = 0.5 * total_res * total_res;
  // throughput assumption per thread (cells/s) for the chosen kernel
  double rate = simd == 2 ? 8e9 : simd == 1 ? 5e9 : 4e8;
  // at most 16 threads are counted, so a thread count above the real core count
  // cannot push a large input into a very long exhaustive search
  double budget = P.bruteCells >= 0 ? P.bruteCells : P.bruteSeconds * rate * min(P.threads, 16);
  bool brute = !P.forcePrefilter && cells <= budget;
  vector<vector<int>> pairsOf;
  if (!brute) {
    choose_seed();
    vector<SeedIndex> idx(SHAPES.size());
    for (size_t k = 0; k < SHAPES.size(); k++) build_index(idx[k], SHAPES[k]);
    prefilter_candidates(idx, pairsOf);
  }
  logmsg("search mode: %s (%.3g DP cells if exhaustive)", brute ? "exhaustive" : "prefiltered", cells);
  hitsOf.assign(NP, {});
  const double logdb = log2(max(1.0, total_res));
  const double logE = log2(P.evalue);
  vector<Aligner*> al(P.threads);
  for (int t = 0; t < P.threads; t++) al[t] = new Aligner(simd);
  atomic<long long> nalign(0);
  parallel_for(NP, P.threads, [&](int a, int tid) {
    Aligner& A = *al[tid];
    const uint8_t* qa = residues.data() + prot_off[a];
    int La = prot_len[a];
    if (La == 0) return;
    A.set_query(qa, La);
    vector<Hit>& out = hitsOf[a];
    long long cnt = 0;
    auto consider = [&](int b) {
      int Lb = prot_len[b];
      if (Lb == 0) return;
      int raw = A.score(residues.data() + prot_off[b], Lb);
      cnt++;
      double bits = raw_to_bits(raw);
      // E = max(La,Lb) * total_residues * 2^-bits
      double log2E = log2((double)max(La, Lb)) + logdb - bits;
      if (log2E <= logE) out.push_back({b, (float)bits});
    };
    if (brute) {
      for (int b = a + 1; b < NP; b++) consider(b);
    } else {
      for (int b : pairsOf[a]) consider(b);
    }
    nalign += cnt;
  });
  for (auto* x : al) delete x;
  size_t nh = 0;
  for (auto& v : hitsOf) nh += v.size();
  logmsg("alignments: %lld, hits kept: %zu", (long long)nalign.load(), nh);
}

// ------------------------------------------------------------ clustering
struct UF {
  vector<int> p;
  explicit UF(int n) : p(n) { iota(p.begin(), p.end(), 0); }
  int f(int x) {
    while (p[x] != x) {
      p[x] = p[p[x]];
      x = p[x];
    }
    return x;
  }
  void u(int a, int b) {
    a = f(a);
    b = f(b);
    if (a == b) return;
    if (a < b)
      p[b] = a;
    else
      p[a] = b;
  }
};

// MCL on one component. nodes: global ids (sorted); edges: local adjacency.
static vector<int> mcl_component(int n, const vector<vector<pair<int, double>>>& g, double inflation) {
  // columns as sparse vectors
  vector<vector<pair<int, double>>> M(n);
  for (int j = 0; j < n; j++) {
    double mx = 0;
    for (auto& e : g[j]) mx = max(mx, e.second);
    if (mx <= 0) mx = 1;
    M[j] = g[j];
    M[j].push_back({j, mx});
    sort(M[j].begin(), M[j].end());
    double s = 0;
    for (auto& e : M[j]) s += e.second;
    for (auto& e : M[j]) e.second /= s;
  }
  vector<double> acc(n, 0.0);
  vector<int> touched;
  vector<char> mark(n, 0);
  const double prune = 1e-5;
  // entries kept per column: 300 for normal components, fewer for huge ones so that
  // one expansion costs at most about n * keep^2 = 1e9 operations
  const size_t keep = (size_t)max(50.0, min(300.0, sqrt(1e9 / max(1, n))));
  for (int it = 0; it < 200; it++) {
    vector<vector<pair<int, double>>> N(n);
    double maxdiff = 0;
    for (int j = 0; j < n; j++) {
      touched.clear();
      for (auto& kj : M[j]) {
        int k = kj.first;
        double v = kj.second;
        for (auto& ik : M[k]) {
          int i = ik.first;
          if (!mark[i]) {
            mark[i] = 1;
            touched.push_back(i);
          }
          acc[i] += ik.second * v;
        }
      }
      sort(touched.begin(), touched.end());
      vector<pair<int, double>> col;
      col.reserve(touched.size());
      double s = 0;
      for (int i : touched) {
        double v = pow(acc[i], inflation);
        col.push_back({i, v});
        s += v;
        acc[i] = 0;
        mark[i] = 0;
      }
      vector<pair<int, double>> pr;
      pr.reserve(col.size());
      double s2 = 0;
      for (auto& e : col) {
        double v = e.second / s;
        if (v >= prune) {
          pr.push_back({e.first, v});
          s2 += v;
        }
      }
      if (pr.size() > keep) {
        vector<pair<int, double>> tmp = pr;
        nth_element(tmp.begin(), tmp.begin() + keep, tmp.end(),
                    [](const pair<int, double>& a, const pair<int, double>& b) {
                      return a.second > b.second || (a.second == b.second && a.first < b.first);
                    });
        tmp.resize(keep);
        sort(tmp.begin(), tmp.end());
        pr = tmp;
        s2 = 0;
        for (auto& e : pr) s2 += e.second;
      }
      for (auto& e : pr) e.second /= s2;
      // diff vs previous column
      size_t x = 0, y = 0;
      const auto& old = M[j];
      while (x < old.size() || y < pr.size()) {
        if (y >= pr.size() || (x < old.size() && old[x].first < pr[y].first)) {
          maxdiff = max(maxdiff, old[x].second);
          x++;
        } else if (x >= old.size() || pr[y].first < old[x].first) {
          maxdiff = max(maxdiff, pr[y].second);
          y++;
        } else {
          maxdiff = max(maxdiff, fabs(old[x].second - pr[y].second));
          x++;
          y++;
        }
      }
      N[j].swap(pr);
    }
    M.swap(N);
    if (maxdiff < 1e-9) break;
  }
  UF uf(n);
  for (int j = 0; j < n; j++)
    for (auto& e : M[j])
      if (e.second > 1e-6) uf.u(e.first, j);
  vector<int> lab(n);
  for (int j = 0; j < n; j++) lab[j] = uf.f(j);
  return lab;
}

// Per-species duplication propensity: fraction of multi-species clusters in which
// the species has two or more members. Optionally returns the number of
// multi-species clusters each species takes part in.
static vector<double> duplication_propensity(const vector<int>& label, vector<double>* presence = nullptr) {
  vector<vector<int>> mem(NP);
  for (int a = 0; a < NP; a++) mem[label[a]].push_back(a);
  vector<double> dupN(NS, 0), presN(NS, 0);
  vector<int> cnt(NS, 0);
  vector<int> sps;
  for (int l = 0; l < NP; l++) {
    if (mem[l].size() < 2) continue;
    sps.clear();
    for (int a : mem[l]) {
      if (cnt[prot_sp[a]]++ == 0) sps.push_back(prot_sp[a]);
    }
    if (sps.size() >= 2)
      for (int sp : sps) {
        presN[sp] += 1;
        if (cnt[sp] >= 2) dupN[sp] += 1;
      }
    for (int sp : sps) cnt[sp] = 0;
  }
  vector<double> rate(NS, 0.0);
  for (int sp = 0; sp < NS; sp++) rate[sp] = presN[sp] > 0 ? dupN[sp] / presN[sp] : 0.0;
  if (presence) *presence = presN;
  return rate;
}

// Split clusters that look like fusions of paralogous families: two or more
// species that are NOT duplication-rich carry two or more copies. Such a cluster
// is re-clustered with MCL at increasing inflation; the first split that at least
// halves the number of (cluster, species) duplications in non-duplication-rich
// species is accepted.
static void split_fused_clusters(const vector<vector<pair<int, double>>>& G, vector<int>& label) {
  vector<double> rate = duplication_propensity(label);
  double maxRate = 0;
  for (double r : rate) maxRate = max(maxRate, r);
  const double dupThr = max(P.mergeMinDup, P.mergeRelDup * maxRate);
  vector<char> dupRich(NS, 0);
  for (int sp = 0; sp < NS; sp++) dupRich[sp] = rate[sp] >= dupThr;
  vector<vector<int>> mem(NP);
  for (int a = 0; a < NP; a++) mem[label[a]].push_back(a);
  auto excess = [&](const vector<int>& members, vector<int>& cnt) {
    int e = 0;
    for (int a : members)
      if (!dupRich[prot_sp[a]] && ++cnt[prot_sp[a]] == 2) e++;
    for (int a : members) cnt[prot_sp[a]] = 0;
    return e;
  };
  vector<int> roots;
  {
    vector<int> cnt(NS, 0);
    for (int l = 0; l < NP; l++)
      if (mem[l].size() >= 4 && excess(mem[l], cnt) >= P.splitMinExcess) roots.push_back(l);
  }
  vector<vector<int>> newLab(roots.size());
  parallel_for((int)roots.size(), P.threads, [&](int ci, int) {
    const vector<int>& m = mem[roots[ci]];
    int n = (int)m.size();
    vector<int> cnt(NS, 0);
    int e0 = excess(m, cnt);
    vector<vector<pair<int, double>>> g(n);
    for (int x = 0; x < n; x++)
      for (auto& e : G[m[x]]) {
        auto it = lower_bound(m.begin(), m.end(), e.first);
        if (it != m.end() && *it == e.first) g[x].push_back({(int)(it - m.begin()), e.second});
      }
    auto try_split = [&](const vector<int>& lab) {
      vector<vector<int>> parts(n);
      for (int x = 0; x < n; x++) parts[lab[x]].push_back(m[x]);
      int e1 = 0, np = 0;
      for (auto& pt : parts)
        if (!pt.empty()) {
          e1 += excess(pt, cnt);
          np++;
        }
      if (np >= 2 && 2 * e1 <= e0) {
        newLab[ci].resize(n);
        for (int x = 0; x < n; x++) newLab[ci][x] = m[lab[x]];
        return true;
      }
      return false;
    };
    static const double infl[3] = {2.5, 4.0, 7.0};
    for (double I : infl)
      if (try_split(mcl_component(n, g, I))) return;
    // fallback: connected components of strict reciprocal best hits inside the
    // cluster (edge weights rank partners exactly like nsim within a species pair)
    vector<double> bestW((size_t)n * NS, 0.0);
    for (int x = 0; x < n; x++)
      for (auto& e : g[x]) {
        double& b = bestW[(size_t)x * NS + prot_sp[m[e.first]]];
        b = max(b, e.second);
      }
    UF uf(n);
    for (int x = 0; x < n; x++)
      for (auto& e : g[x]) {
        int y = e.first;
        if (prot_sp[m[x]] == prot_sp[m[y]]) continue;
        if (e.second >= bestW[(size_t)x * NS + prot_sp[m[y]]] && e.second >= bestW[(size_t)y * NS + prot_sp[m[x]]])
          uf.u(x, y);
      }
    vector<int> lab(n);
    for (int x = 0; x < n; x++) lab[x] = uf.f(x);
    try_split(lab);
  });
  size_t nsplit = 0;
  for (size_t ci = 0; ci < roots.size(); ci++) {
    if (newLab[ci].empty()) continue;
    const vector<int>& m = mem[roots[ci]];
    for (size_t x = 0; x < m.size(); x++) label[m[x]] = newLab[ci][x];
    nsplit++;
  }
  logmsg("fusion check: %zu candidate clusters, %zu split", roots.size(), nsplit);
}

// Absorb lineage-restricted clusters. A cluster C2 is merged into cluster C1 when
//   (1) C1 covers more species than C2 (optionally: C2's species set must be a
//       strict subset of C1's, --merge-subset=1),
//   (2) C1 is the best external target of C2's members (containment similarity
//       bits/min(self bits), summed over members) and beats any other cluster by
//       mergeMargin,
//   (3) the mean best similarity of C2's members to C1 is at least mergeRatio
//       times the median within-C1 cross-species similarity (C2 is about as close
//       to C1 as C1's own members are to each other), and
//   (4) every species of C2 is duplication-rich (propensity >= max(mergeMinDup,
//       mergeRelDup x highest propensity)), and
//   (5) globally, at least one well-represented species is NOT duplication-rich
//       (an outgroup that places the duplications after the root).
// Such clusters are most parsimoniously explained as duplicates that arose after
// the root (e.g. faster-evolving ohnologs from a whole-genome duplication).
static void merge_subclusters(const vector<vector<Hit>>& adj, vector<int>& label) {
  vector<vector<int>> mem(NP);
  for (int a = 0; a < NP; a++) mem[label[a]].push_back(a);
  vector<int> labs;
  for (int l = 0; l < NP; l++)
    if (!mem[l].empty()) labs.push_back(l);
  vector<vector<int>> spset(NP);
  for (int l : labs) {
    auto& v = spset[l];
    for (int a : mem[l]) v.push_back(prot_sp[a]);
    sort(v.begin(), v.end());
    v.erase(unique(v.begin(), v.end()), v.end());
  }
  auto csim = [&](int a, int b, float bits) { return bits / min(self_bits[a], self_bits[b]); };
  vector<double> presN;
  vector<double> dupRate = duplication_propensity(label, &presN);
  double maxRate = 0.0, maxPres = 0.0;
  for (double r : dupRate) maxRate = max(maxRate, r);
  for (double c : presN) maxPres = max(maxPres, c);
  const double dupThr = max(P.mergeMinDup, P.mergeRelDup * maxRate);
  {
    string rates;
    for (int s = 0; s < NS && s < 64; s++) {
      char b[32];
      snprintf(b, sizeof(b), "%s%.2f", s ? "," : "", dupRate[s]);
      rates += b;
    }
    logmsg("duplication propensity per species: %s", rates.c_str());
  }
  // Placing a duplication after the root needs an outgroup: a species that takes
  // part in many multi-species clusters (>= 10% of the best-represented species)
  // but is not duplication-rich. If every such species is duplication-rich, the
  // duplications may predate the root (e.g. all species descend from one
  // whole-genome duplication), so nothing is merged.
  if (P.mergeOutgroup) {
    bool outgroup = false;
    for (int s = 0; s < NS; s++)
      if (presN[s] > 0 && presN[s] >= 0.1 * maxPres && dupRate[s] < dupThr) outgroup = true;
    if (!outgroup) {
      logmsg("merge step skipped: every species is duplication-rich (no outgroup lineage)");
      return;
    }
  }
  // median within-cluster cross-species similarity
  vector<double> intMed(NP, 0.0);
  {
    vector<float> vals;
    for (int l : labs) {
      if (mem[l].size() < 2) continue;
      vals.clear();
      for (int a : mem[l])
        for (auto& h : adj[a])
          if (h.t > a && label[h.t] == l && prot_sp[h.t] != prot_sp[a]) vals.push_back((float)csim(a, h.t, h.bits));
      if (vals.empty()) continue;
      sort(vals.begin(), vals.end());
      intMed[l] = vals[vals.size() / 2];
    }
  }
  vector<int> target(NP, -1);
  vector<double> csum(NP, 0.0), bmax(NP, 0.0);
  vector<int> touched, btouched;
  for (int l : labs) {
    bool dupOK = true;
    for (int s : spset[l])
      if (dupRate[s] < dupThr) dupOK = false;
    if (!dupOK) continue;
    touched.clear();
    for (int b : mem[l]) {
      btouched.clear();
      for (auto& h : adj[b]) {
        int c = label[h.t];
        if (c == l) continue;
        double v = csim(b, h.t, h.bits);
        if (bmax[c] == 0.0) btouched.push_back(c);
        if (v > bmax[c]) bmax[c] = v;
      }
      for (int c : btouched) {
        if (csum[c] == 0.0) touched.push_back(c);
        csum[c] += bmax[c];
        bmax[c] = 0.0;
      }
    }
    if (touched.empty()) continue;
    int best = -1, second = -1;
    for (int c : touched) {
      if (best < 0 || csum[c] > csum[best] || (csum[c] == csum[best] && c < best)) {
        second = best;
        best = c;
      } else if (second < 0 || csum[c] > csum[second] || (csum[c] == csum[second] && c < second)) {
        second = c;
      }
    }
    double vb = csum[best], vs = second >= 0 ? csum[second] : 0.0;
    for (int c : touched) csum[c] = 0.0;
    double meanBest = vb / mem[l].size();
    const auto& s2 = spset[l];
    const auto& s1 = spset[best];
    bool subset = s1.size() > s2.size() &&
                  (!P.mergeSubset || includes(s1.begin(), s1.end(), s2.begin(), s2.end()));
    if (!subset || vb < P.mergeMargin * vs || intMed[best] <= 0) continue;
    if (meanBest >= P.mergeRatio * intMed[best]) {
      target[l] = best;
      if (P.logMerges)
        logmsg("merge: %zu proteins / %zu species -> cluster of %zu (ratio %.3f, margin %.2f) %s -> %s",
               mem[l].size(), s2.size(), mem[best].size(), meanBest / intMed[best], vs > 0 ? vb / vs : 1e9,
               prot_id[mem[l][0]].c_str(), prot_id[mem[best][0]].c_str());
    }
  }
  UF uf(NP);
  size_t nm = 0;
  for (int l : labs)
    if (target[l] >= 0) {
      uf.u(l, target[l]);
      nm++;
    }
  for (int a = 0; a < NP; a++) label[a] = uf.f(label[a]);
  logmsg("merged %zu lineage-restricted clusters", nm);
}

static vector<int> infer_groups(const vector<vector<Hit>>& hitsOf) {
  // symmetric adjacency
  vector<vector<Hit>> adj(NP);
  for (int a = 0; a < NP; a++)
    for (auto& h : hitsOf[a]) {
      adj[a].push_back({h.t, h.bits});
      adj[h.t].push_back({a, h.bits});
    }
  for (auto& v : adj) sort(v.begin(), v.end(), [](const Hit& x, const Hit& y) { return x.t < y.t; });
  auto nsim = [&](int a, int b, float bits) { return bits / sqrt(self_bits[a] * self_bits[b]); };
  // best similarity per (protein, species), stored sparsely as sorted (species, value) lists
  vector<vector<pair<int, float>>> bestList(NP);
  {
    vector<float> tmp(NS, 0.f);
    vector<int> used;
    for (int a = 0; a < NP; a++) {
      used.clear();
      for (auto& h : adj[a]) {
        float v = (float)nsim(a, h.t, h.bits);
        int s2 = prot_sp[h.t];
        if (tmp[s2] == 0.f) used.push_back(s2);
        if (v > tmp[s2]) tmp[s2] = v;
      }
      sort(used.begin(), used.end());
      for (int s2 : used) {
        bestList[a].push_back({s2, tmp[s2]});
        tmp[s2] = 0.f;
      }
    }
  }
  auto bestOf = [&](int a, int s2) -> float {
    const auto& v = bestList[a];
    auto it = lower_bound(v.begin(), v.end(), make_pair(s2, -1.0f));
    return (it != v.end() && it->first == s2) ? it->second : 0.f;
  };
  // reciprocal near-best hits and thresholds
  vector<float> thr(NP, 0.f);
  for (int a = 0; a < NP; a++) {
    float mn = 1e30f, mx = 0.f;
    int cnt = 0;
    for (auto& h : adj[a]) {
      int b = h.t;
      float v = (float)nsim(a, b, h.bits);
      mx = max(mx, v);
      if (prot_sp[b] == prot_sp[a]) continue;
      if (v >= P.tol * bestOf(a, prot_sp[b]) && v >= P.tol * bestOf(b, prot_sp[a])) {
        mn = min(mn, v);
        cnt++;
      }
    }
    if (cnt > 0)
      thr[a] = (float)(mn * P.thrScale);
    else
      thr[a] = P.noRbnhMode == 1 ? mx : 1e30f;
  }
  // species-pair normalisation factors: median RBNH similarity per species pair
  vector<double> pairNorm((size_t)NS * NS, 1.0);
  if (P.weightMode == 1) {
    vector<vector<float>> vals((size_t)NS * NS);
    for (int a = 0; a < NP; a++)
      for (auto& h : adj[a]) {
        int b = h.t;
        if (b <= a || prot_sp[b] == prot_sp[a]) continue;
        float v = (float)nsim(a, b, h.bits);
        if (v >= P.tol * bestOf(a, prot_sp[b]) && v >= P.tol * bestOf(b, prot_sp[a])) {
          int s1 = min(prot_sp[a], prot_sp[b]), s2 = max(prot_sp[a], prot_sp[b]);
          vals[(size_t)s1 * NS + s2].push_back(v);
        }
      }
    for (int s1 = 0; s1 < NS; s1++)
      for (int s2 = s1 + 1; s2 < NS; s2++) {
        auto& v = vals[(size_t)s1 * NS + s2];
        double m = 1.0;
        if (!v.empty()) {
          sort(v.begin(), v.end());
          m = v[v.size() / 2];
        }
        pairNorm[(size_t)s1 * NS + s2] = pairNorm[(size_t)s2 * NS + s1] = max(m, 1e-3);
      }
    for (int s = 0; s < NS; s++) {
      double mx = 0;
      for (int s2 = 0; s2 < NS; s2++)
        if (s2 != s) mx = max(mx, pairNorm[(size_t)s * NS + s2]);
      pairNorm[(size_t)s * NS + s] = mx > 0 ? mx : 1.0;
    }
  }
  // edges
  vector<vector<pair<int, double>>> G(NP);
  size_t nedges = 0;
  for (int a = 0; a < NP; a++)
    for (auto& h : adj[a]) {
      int b = h.t;
      if (b <= a) continue;
      float v = (float)nsim(a, b, h.bits);
      bool rbnh = prot_sp[a] != prot_sp[b] && v >= P.tol * bestOf(a, prot_sp[b]) &&
                  v >= P.tol * bestOf(b, prot_sp[a]);
      bool keep = rbnh;
      if (!keep) {
        if (P.edgeMode == 1)
          keep = v >= thr[a] && v >= thr[b];
        else if (P.edgeMode == 2)
          keep = v >= thr[a] || v >= thr[b];
      }
      if (!keep) continue;
      double w = v / pairNorm[(size_t)prot_sp[a] * NS + prot_sp[b]];
      G[a].push_back({b, w});
      G[b].push_back({a, w});
      nedges++;
    }
  logmsg("orthology graph: %zu edges", nedges);
  UF uf(NP);
  for (int a = 0; a < NP; a++)
    for (auto& e : G[a]) uf.u(a, e.first);
  vector<int> comp(NP);
  for (int a = 0; a < NP; a++) comp[a] = uf.f(a);
  vector<int> label(NP);
  for (int a = 0; a < NP; a++) label[a] = comp[a];
  if (P.cluster == 1) {
    // gather components
    vector<vector<int>> members(NP);
    for (int a = 0; a < NP; a++) members[comp[a]].push_back(a);
    vector<int> roots;
    for (int a = 0; a < NP; a++)
      if (comp[a] == a && members[a].size() >= 3) roots.push_back(a);
    // biggest first for load balance (deterministic order of results anyway)
    sort(roots.begin(), roots.end(), [&](int x, int y) {
      return members[x].size() > members[y].size() || (members[x].size() == members[y].size() && x < y);
    });
    size_t maxc = 0;
    for (int r : roots) maxc = max(maxc, members[r].size());
    logmsg("MCL on %zu components (largest %zu)", roots.size(), maxc);
    vector<vector<int>> labs(roots.size());
    parallel_for((int)roots.size(), P.threads, [&](int ci, int) {
      const vector<int>& mem = members[roots[ci]];
      int n = (int)mem.size();
      vector<vector<pair<int, double>>> g(n);
      for (int x = 0; x < n; x++) {
        int a = mem[x];
        for (auto& e : G[a]) {
          int y = (int)(lower_bound(mem.begin(), mem.end(), e.first) - mem.begin());
          g[x].push_back({y, e.second});
        }
      }
      vector<int> lab = mcl_component(n, g, P.inflation);
      labs[ci].resize(n);
      for (int x = 0; x < n; x++) labs[ci][x] = mem[lab[x]];
    });
    for (size_t ci = 0; ci < roots.size(); ci++) {
      const vector<int>& mem = members[roots[ci]];
      for (size_t x = 0; x < mem.size(); x++) label[mem[x]] = labs[ci][x];
    }
  }
  if (P.split) split_fused_clusters(G, label);
  if (P.merge) merge_subclusters(adj, label);
  return label;
}

// ------------------------------------------------------------------ output
static void write_output(const string& path, const vector<int>& label) {
  // canonical group order: by smallest member index
  vector<int> firstOf(NP, -1);
  vector<int> order;
  for (int a = 0; a < NP; a++) {
    int l = label[a];
    if (firstOf[l] < 0) {
      firstOf[l] = (int)order.size();
      order.push_back(l);
    }
  }
  FILE* f = fopen(path.c_str(), "wb");
  if (!f) die("cannot write %s", path.c_str());
  vector<vector<int>> groups(order.size());
  for (int a = 0; a < NP; a++) groups[firstOf[label[a]]].push_back(a);
  int width = 7;
  for (size_t g = 0; g < groups.size(); g++)
    for (int a : groups[g]) fprintf(f, "OG%0*zu\t%s\n", width, g + 1, prot_id[a].c_str());
  if (fclose(f) != 0) die("write failed for %s", path.c_str());
  size_t sing = 0;
  for (auto& g : groups) sing += g.size() == 1;
  logmsg("wrote %zu groups (%zu singletons) for %d proteins", groups.size(), sing, NP);
}

static void dump_hits(const string& path, const vector<vector<Hit>>& hitsOf) {
  FILE* f = fopen(path.c_str(), "wb");
  if (!f) die("cannot write %s", path.c_str());
  for (int a = 0; a < NP; a++)
    for (auto& h : hitsOf[a])
      fprintf(f, "%s\t%s\t%.2f\t%.2f\t%.2f\t%d\t%d\n", prot_id[a].c_str(), prot_id[h.t].c_str(), h.bits,
              self_bits[a], self_bits[h.t], prot_sp[a], prot_sp[h.t]);
  fclose(f);
}

static void parse_param(const string& kv) {
  size_t eq = kv.find('=');
  if (kv.rfind("--", 0) != 0 || eq == string::npos) die("bad option %s", kv.c_str());
  string k = kv.substr(2, eq - 2), v = kv.substr(eq + 1);
  if (k == "evalue") P.evalue = atof(v.c_str());
  else if (k == "tol") P.tol = atof(v.c_str());
  else if (k == "thr-scale") P.thrScale = atof(v.c_str());
  else if (k == "edge-mode") P.edgeMode = atoi(v.c_str());
  else if (k == "cluster") P.cluster = atoi(v.c_str());
  else if (k == "inflation") P.inflation = atof(v.c_str());
  else if (k == "weight-mode") P.weightMode = atoi(v.c_str());
  else if (k == "brute-cells") P.bruteCells = atof(v.c_str());
  else if (k == "force-prefilter") P.forcePrefilter = atoi(v.c_str());
  else if (k == "max-cand") P.maxCand = atoi(v.c_str());
  else if (k == "min-ungapped") P.minUngapped = atoi(v.c_str());
  else if (k == "band") P.band = atoi(v.c_str());
  else if (k == "seed-weight") P.seedWeight = atoi(v.c_str());
  else if (k == "target-hits") P.targetHits = atof(v.c_str());
  else if (k == "brute-seconds") P.bruteSeconds = atof(v.c_str());
  else if (k == "simd") P.simd = atoi(v.c_str());
  else if (k == "no-rbnh") P.noRbnhMode = atoi(v.c_str());
  else if (k == "merge") P.merge = atoi(v.c_str());
  else if (k == "merge-margin") P.mergeMargin = atof(v.c_str());
  else if (k == "merge-ratio") P.mergeRatio = atof(v.c_str());
  else if (k == "merge-min-dup") P.mergeMinDup = atof(v.c_str());
  else if (k == "merge-rel-dup") P.mergeRelDup = atof(v.c_str());
  else if (k == "merge-outgroup") P.mergeOutgroup = atoi(v.c_str());
  else if (k == "merge-subset") P.mergeSubset = atoi(v.c_str());
  else if (k == "log-merges") P.logMerges = atoi(v.c_str());
  else if (k == "split") P.split = atoi(v.c_str());
  else if (k == "split-min-excess") P.splitMinExcess = atoi(v.c_str());
  else if (k == "dump") P.dump = v;
  else if (k == "verbose") g_verbose = atoi(v.c_str()) != 0;
  else die("unknown option %s", k.c_str());
}

int main(int argc, char** argv) {
  g_t0 = now_s();
  // limit glibc malloc arenas: each extra arena reserves 64 MB of address space,
  // which matters under virtual-memory limits (real usage is small)
#ifdef M_ARENA_MAX
  mallopt(M_ARENA_MAX, 2);
#endif
  if (argc < 3) {
    fprintf(stderr, "usage: ortholoom <proteomes.tar> <out.tsv> [threads] [--key=value ...]\n");
    return 2;
  }
  string tarpath = argv[1], outpath = argv[2];
  P.threads = argc >= 4 ? max(1, atoi(argv[3])) : 1;
  for (int i = 4; i < argc; i++) parse_param(argv[i]);
  init_tables();
  load_input(tarpath);
  logmsg("loaded %d proteins from %d proteomes (%.0f residues)", NP, NS, total_res);
  vector<vector<Hit>> hitsOf;
  run_search(hitsOf);
  if (!P.dump.empty()) dump_hits(P.dump, hitsOf);
  vector<int> label = infer_groups(hitsOf);
  write_output(outpath, label);
  logmsg("done");
  return 0;
}
