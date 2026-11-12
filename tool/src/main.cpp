// Sabrefish: protein homology search (seed - ungapped filter - gapped SW)
// Self-contained; no external libraries.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <cmath>
#include <vector>
#include <string>
#include <algorithm>
#include <thread>
#include <atomic>
#include <mutex>
#include <array>
#include <fcntl.h>
#include <unistd.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <emmintrin.h>
#include <smmintrin.h>

// ------------------------------------------------------------------ matrices
// amino acid order: A R N D C Q E G H I L K M F P S T W Y V X
static const char* AAORDER = "ARNDCQEGHILKMFPSTWYVX";
enum { NA = 21 };

static const int8_t B62[21][21] = {
//  A   R   N   D   C   Q   E   G   H   I   L   K   M   F   P   S   T   W   Y   V   X
 { 4, -1, -2, -2,  0, -1, -1,  0, -2, -1, -1, -1, -1, -2, -1,  1,  0, -3, -2,  0, -1},
 {-1,  5,  0, -2, -3,  1,  0, -2,  0, -3, -2,  2, -1, -3, -2, -1, -1, -3, -2, -3, -1},
 {-2,  0,  6,  1, -3,  0,  0,  0,  1, -3, -3,  0, -2, -3, -2,  1,  0, -4, -2, -3, -1},
 {-2, -2,  1,  6, -3,  0,  2, -1, -1, -3, -4, -1, -3, -3, -1,  0, -1, -4, -3, -3, -1},
 { 0, -3, -3, -3,  9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1, -1},
 {-1,  1,  0,  0, -3,  5,  2, -2,  0, -3, -2,  1,  0, -3, -1,  0, -1, -2, -1, -2, -1},
 {-1,  0,  0,  2, -4,  2,  5, -2,  0, -3, -3,  1, -2, -3, -1,  0, -1, -3, -2, -2, -1},
 { 0, -2,  0, -1, -3, -2, -2,  6, -2, -4, -4, -2, -3, -3, -2,  0, -2, -2, -3, -3, -1},
 {-2,  0,  1, -1, -3,  0,  0, -2,  8, -3, -3, -1, -2, -1, -2, -1, -2, -2,  2, -3, -1},
 {-1, -3, -3, -3, -1, -3, -3, -4, -3,  4,  2, -3,  1,  0, -3, -2, -1, -3, -1,  3, -1},
 {-1, -2, -3, -4, -1, -2, -3, -4, -3,  2,  4, -2,  2,  0, -3, -2, -1, -2, -1,  1, -1},
 {-1,  2,  0, -1, -3,  1,  1, -2, -1, -3, -2,  5, -1, -3, -1,  0, -1, -3, -2, -2, -1},
 {-1, -1, -2, -3, -1,  0, -2, -3, -2,  1,  2, -1,  5,  0, -2, -1, -1, -1, -1,  1, -1},
 {-2, -3, -3, -3, -2, -3, -3, -3, -1,  0,  0, -3,  0,  6, -4, -2, -2,  1,  3, -1, -1},
 {-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4,  7, -1, -1, -4, -3, -2, -1},
 { 1, -1,  1,  0, -1,  0,  0,  0, -1, -2, -2,  0, -1, -2, -1,  4,  1, -3, -2, -2, -1},
 { 0, -1,  0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1,  1,  5, -2, -2,  0, -1},
 {-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1,  1, -4, -3, -2, 11,  2, -3, -1},
 {-2, -2, -2, -3, -2, -1, -2, -3,  2, -1, -1, -2, -1,  3, -3, -2, -2,  2,  7, -1, -1},
 { 0, -3, -3, -3, -1, -2, -2, -3, -3,  3,  1, -2,  1, -1, -2, -2,  0, -3, -1,  4, -1},
 {-1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
};

// BLOSUM45 (same order)
static const int8_t B45[21][21] = {
 { 5, -2, -1, -2, -1, -1, -1,  0, -2, -1, -1, -1, -1, -2, -1,  1,  0, -2, -2,  0, -1},
 {-2,  7,  0, -1, -3,  1,  0, -2,  0, -3, -2,  3, -1, -2, -2, -1, -1, -2, -1, -2, -1},
 {-1,  0,  6,  2, -2,  0,  0,  0,  1, -2, -3,  0, -2, -2, -2,  1,  0, -4, -2, -3, -1},
 {-2, -1,  2,  7, -3,  0,  2, -1,  0, -4, -3,  0, -3, -4, -1,  0, -1, -4, -2, -3, -1},
 {-1, -3, -2, -3, 12, -3, -3, -3, -3, -3, -2, -3, -2, -2, -4, -1, -1, -5, -3, -1, -1},
 {-1,  1,  0,  0, -3,  6,  2, -2,  1, -2, -2,  1,  0, -4, -1,  0, -1, -2, -1, -3, -1},
 {-1,  0,  0,  2, -3,  2,  6, -2,  0, -3, -2,  1, -2, -3,  0,  0, -1, -3, -2, -3, -1},
 { 0, -2,  0, -1, -3, -2, -2,  7, -2, -4, -3, -2, -2, -3, -2,  0, -2, -2, -3, -3, -1},
 {-2,  0,  1,  0, -3,  1,  0, -2, 10, -3, -2, -1,  0, -2, -2, -1, -2, -3,  2, -3, -1},
 {-1, -3, -2, -4, -3, -2, -3, -4, -3,  5,  2, -3,  2,  0, -2, -2, -1, -2,  0,  3, -1},
 {-1, -2, -3, -3, -2, -2, -2, -3, -2,  2,  5, -3,  2,  1, -3, -3, -1, -2,  0,  1, -1},
 {-1,  3,  0,  0, -3,  1,  1, -2, -1, -3, -3,  5, -1, -3, -1, -1, -1, -2, -1, -2, -1},
 {-1, -1, -2, -3, -2,  0, -2, -2,  0,  2,  2, -1,  6,  0, -2, -2, -1, -2,  0,  1, -1},
 {-2, -2, -2, -4, -2, -4, -3, -3, -2,  0,  1, -3,  0,  8, -3, -2, -1,  1,  3,  0, -1},
 {-1, -2, -2, -1, -4, -1,  0, -2, -2, -2, -3, -1, -2, -3,  9, -1, -1, -3, -3, -3, -1},
 { 1, -1,  1,  0, -1,  0,  0,  0, -1, -2, -3, -1, -2, -2, -1,  4,  2, -4, -2, -1, -1},
 { 0, -1,  0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -1, -1,  2,  5, -3, -1,  0, -1},
 {-2, -2, -4, -4, -5, -2, -3, -2, -3, -2, -2, -2, -2,  1, -3, -4, -3, 15,  3, -3, -1},
 {-2, -1, -2, -2, -3, -1, -2, -3,  2,  0,  0, -1,  0,  3, -3, -2, -1,  3,  8, -1, -1},
 { 0, -2, -3, -3, -1, -3, -3, -3, -3,  3,  1, -2,  1,  0, -3, -1,  0, -3, -1,  5, -1},
 {-1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1},
};

static int8_t SM[21][21];
static int8_t SM_MIN = -4;

// Karlin-Altschul parameters (BLAST tables)
static double KA_LAMBDA = 0.267, KA_K = 0.041, KA_H = 0.14, KA_ALPHA = 1.9, KA_BETA = -30.0;

// Robinson & Robinson frequencies in A R N D C Q E G H I L K M F P S T W Y V order
static const double BGF_ORD[20] = {
 0.07805,0.05129,0.04487,0.05364,0.01925,0.04264,0.06295,0.07377,0.02199,0.05142,
 0.09019,0.05744,0.02243,0.03856,0.05203,0.07120,0.05841,0.01330,0.03216,0.06441};

static uint8_t AACODE[256];

static void init_codes() {
    for (int i = 0; i < 256; ++i) AACODE[i] = 20;  // X
    for (int i = 0; i < 20; ++i) {
        AACODE[(unsigned char)AAORDER[i]] = (uint8_t)i;
        AACODE[(unsigned char)(AAORDER[i] + 32)] = (uint8_t)i;  // lowercase
    }
}

// reduced alphabets
static uint8_t RED[21];
static int NRED = 10;
static void init_reduced(int which) {
    const char* g10[] = {"LVIM","C","A","G","ST","P","FYW","EDNQ","KR","H"};
    const char* g13[] = {"LVIM","C","A","G","S","T","P","FYW","ED","NQ","K","R","H"};
    const char* g15[] = {"LM","IV","C","A","G","S","T","P","F","YW","E","D","NQ","KR","H"};
    const char* g8[]  = {"LVIMC","AG","ST","P","FYW","EDNQ","KR","H"};
    const char* g11[] = {"LVIM","C","A","G","ST","P","FY","W","EDNQ","KR","H"};
    const char** g; int n;
    if (which == 8) { g = g8; n = 8; }
    else if (which == 11) { g = g11; n = 11; }
    else if (which == 13) { g = g13; n = 13; }
    else if (which == 15) { g = g15; n = 15; }
    else { g = g10; n = 10; }
    NRED = n;
    for (int i = 0; i < 21; ++i) RED[i] = 15;  // invalid
    for (int i = 0; i < n; ++i)
        for (const char* p = g[i]; *p; ++p) RED[AACODE[(unsigned char)*p]] = (uint8_t)i;
}

// ------------------------------------------------------------------ shapes
static const char* SHAPES_W7[] = {
 "1101011001","11010010101","1110100011","11000101011","101100110101",
 "1011010001001","110010100101","11100100011","1010011000101","1101000110001",
 "111001010001","110100011001","10110001010011","1100101001001","1110001001001",
 "101010011001"};
static const char* SHAPES_W8[] = {
 "111010011001","1101001010101","11100010010101","110100110001001","1011010010011",
 "11001010100101","1110010001011","101100101001011","1101100010010001","11010001100101",
 "111000101000111","1100110100100101","10110100011001","1110100100010101",
 "1101001000110011","110011000101001001"};
static const char* SHAPES_W9[] = {
 "1110100110010101","11010010101001011","111001000110010101","1101100101000110001",
 "1011010001100101","110110010010001011","1110010100110001","11010011000101001001",
 "1100101101000100101","111010001001010011","1101000110100101001","10110011010001011",
 "1110001100101000101","110100101100110001","1101011000100100101","111001001010011"};
static const char* SHAPES_W10[] = {
 "11101001100101011","110100101010010111","1110010001100101101","11011001010001100101",
 "101101000110010111","1101100100100011011","11100101001100010101","110100110001010011011",
 "1100101101001001101","1110100010011010011","11010001101001011001","101100110100010011011",
 "1110011000101001101","1101001011000110101","110101100100110001011","1110010100110100011"};
static const char* SHAPES_W11[] = {
 "111010011001010111","1101001010100101111","11100100011001011011","110110010100011001011",
 "1011010001100101111","11011001001000110111","111001010011000101101","1101001100010100110111",
 "11001011010010011011","1110100010011010111","110100011010010110011","1011001101000100110111",
 "11100110001010011101","1101001011000110111","1101011001001100010111","11100101001101000111"};
static const char* SHAPES_W12[] = {
 "1110100110010101111","11010010101001011111","111001000110010110111","1101100101000110010111",
 "10110100011001011111","110110010010001101111","11100101001100010111011","1101001100010100110111",
 "110010110100100110111","111010001001101001111","1101000110100101100111","101100110100010011111",
 "111000110010100011011011","1101001011000110100111","110101100100110001011011","1110010100110100011101"};
static const char* SHAPES_W13[] = {
 "11101001100101011111","110100101010010111111","1110010001100101101111","11011001010001100101111",
 "101101000110010111111","1101100100100011011111","111001010011000101101101","110100110001010011011101",
 "1100101101001001101111","1110100010011010011111","11010001101001011001111","101100110100010011011111",
 "1110011000101001101111","1101001011000110101111","110101100100110001011111","1110010100110100011111"};
static const char* SHAPES_W14[] = {
 "111010011001010111111","1101001010100101111111","11100100011001011011111","110110010100011001011111",
 "1011010001100101111111","11011001001000110111111","111001010011000101101111","1101001100010100110111111",
 "11001011010010011011111","1110100010011010111111","110100011010010110011111","1011001101000100110111111",
 "11100110001010011101111","1101001011000110111111","1101011001001100010111111","11100101001101000111111"};

struct Shape { int span; int w; uint8_t off[16]; };
static std::vector<Shape> SHAPES;

static void set_shapes(int weight, int nshapes) {
    const char** tbl;
    switch (weight) {
        case 7:  tbl = SHAPES_W7; break;
        case 8:  tbl = SHAPES_W8; break;
        case 9:  tbl = SHAPES_W9; break;
        case 10: tbl = SHAPES_W10; break;
        case 11: tbl = SHAPES_W11; break;
        case 12: tbl = SHAPES_W12; break;
        case 13: tbl = SHAPES_W13; break;
        default: tbl = SHAPES_W14; break;
    }
    SHAPES.clear();
    for (int i = 0; i < nshapes && i < 16; ++i) {
        Shape s; s.w = 0;
        const char* p = tbl[i];
        int len = (int)strlen(p);
        for (int j = 0; j < len; ++j) if (p[j] == '1') s.off[s.w++] = (uint8_t)j;
        s.span = len;
        SHAPES.push_back(s);
    }
}

static inline uint64_t hash64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

// ------------------------------------------------------------------ files
struct Mapped { const char* data; size_t size; int fd; };
static Mapped map_file(const char* path) {
    Mapped m{nullptr, 0, -1};
    int fd = open(path, O_RDONLY);
    if (fd < 0) { fprintf(stderr, "cannot open %s\n", path); exit(2); }
    struct stat st; fstat(fd, &st);
    m.size = (size_t)st.st_size;
    if (m.size == 0) { fprintf(stderr, "empty %s\n", path); exit(2); }
    void* p = mmap(nullptr, m.size, PROT_READ, MAP_PRIVATE, fd, 0);
    if (p == MAP_FAILED) { fprintf(stderr, "mmap failed %s\n", path); exit(2); }
    m.data = (const char*)p; m.fd = fd;
    return m;
}

// ------------------------------------------------------------------ queries
struct QuerySet {
    std::vector<std::string> name;
    std::vector<uint32_t> off, len;
    std::vector<uint8_t> res;
    std::vector<uint8_t> red;
    std::vector<uint8_t> mask;
    std::vector<uint32_t> owner;
    size_t total = 0;
};

static void load_queries(const char* path, QuerySet& q) {
    Mapped m = map_file(path);
    const char* p = m.data; const char* end = m.data + m.size;
    while (p < end) {
        if (*p != '>') { ++p; continue; }
        const char* nb = p + 1;
        const char* ne = nb;
        while (ne < end && *ne != '\n' && *ne != '\r' && *ne != ' ' && *ne != '\t') ++ne;
        std::string nm(nb, ne - nb);
        while (p < end && *p != '\n') ++p;
        ++p;
        uint32_t start = (uint32_t)q.res.size();
        while (p < end && *p != '>') {
            char c = *p++;
            if ((unsigned char)c <= ' ') continue;
            q.res.push_back(AACODE[(unsigned char)c]);
        }
        q.name.push_back(nm);
        q.off.push_back(start);
        q.len.push_back((uint32_t)q.res.size() - start);
    }
    munmap((void*)m.data, m.size); close(m.fd);
    q.red.resize(q.res.size());
    for (size_t i = 0; i < q.res.size(); ++i) q.red[i] = RED[q.res[i]];
    q.owner.resize(q.res.size());
    for (size_t i = 0; i < q.name.size(); ++i)
        for (uint32_t j = 0; j < q.len[i]; ++j) q.owner[q.off[i] + j] = (uint32_t)i;
    q.total = q.res.size();
}

// --------------------------------------------------- low complexity masking
static void mask_lowcomplexity(const uint8_t* red, int len, uint8_t* out,
                               int win, double minent) {
    for (int i = 0; i < len; ++i) out[i] = 0;
    if (len < win) return;
    int cnt[16] = {0};
    for (int i = 0; i < win; ++i) if (red[i] < 16) cnt[red[i]]++;
    double lw = log((double)win);
    for (int i = 0; i + win <= len; ++i) {
        if (i > 0) {
            if (red[i - 1] < 16) cnt[red[i - 1]]--;
            if (red[i + win - 1] < 16) cnt[red[i + win - 1]]++;
        }
        double h = 0;
        for (int k = 0; k < 16; ++k) if (cnt[k]) h -= cnt[k] * (log((double)cnt[k]) - lw);
        h /= win;
        if (h < minent) { for (int j = 0; j < win; ++j) out[i + j] = 1; }
    }
}

// ------------------------------------------------------------------ index
struct SeedIndex {
    uint64_t* tab = nullptr;
    size_t nslots = 0, mask = 0;
    size_t nentries = 0;
};
static size_t next_pow2(size_t x) { size_t n = 1; while (n < x) n <<= 1; return n; }

static void build_index(const QuerySet& q, SeedIndex& ix, double load, bool use_mask) {
    size_t maxentries = 0;
    for (size_t i = 0; i < q.len.size(); ++i)
        for (size_t s = 0; s < SHAPES.size(); ++s)
            if ((int)q.len[i] >= SHAPES[s].span) maxentries += q.len[i] - SHAPES[s].span + 1;
    size_t slots = next_pow2((size_t)(maxentries / load) + 16);
    if (slots < 1024) slots = 1024;
    ix.nslots = slots; ix.mask = slots - 1;
    size_t bytes = slots * 8;
    void* p = mmap(nullptr, bytes, PROT_READ | PROT_WRITE,
                   MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
    if (p == MAP_FAILED) { fprintf(stderr, "index alloc failed (%zu MB)\n", bytes >> 20); exit(2); }
#ifdef MADV_HUGEPAGE
    madvise(p, bytes, MADV_HUGEPAGE);
#endif
    ix.tab = (uint64_t*)p;

    for (size_t i = 0; i < q.len.size(); ++i) {
        const uint8_t* red = &q.red[q.off[i]];
        const uint8_t* msk = use_mask ? &q.mask[q.off[i]] : nullptr;
        int L = (int)q.len[i];
        for (size_t s = 0; s < SHAPES.size(); ++s) {
            const Shape& sh = SHAPES[s];
            if (L < sh.span) continue;
            uint64_t sseed = hash64(0x1234567ULL + s * 0x9e3779b9ULL);
            for (int pos = 0; pos + sh.span <= L; ++pos) {
                if (msk && msk[pos]) continue;
                uint64_t key = 0; bool ok = true;
                for (int k = 0; k < sh.w; ++k) {
                    uint8_t c = red[pos + sh.off[k]];
                    if (c >= 16) { ok = false; break; }
                    key = (key << 4) | c;
                }
                if (!ok) continue;
                uint64_t h = hash64(key ^ sseed);
                uint32_t fp = (uint32_t)(h >> 32) | 1u;
                size_t slot = (size_t)h & ix.mask;
                uint64_t ent = ((uint64_t)fp << 32) | (uint64_t)(q.off[i] + pos);
                while (ix.tab[slot] != 0) slot = (slot + 1) & ix.mask;
                ix.tab[slot] = ent;
                ix.nentries++;
            }
        }
    }
}

// ------------------------------------------------------------------ SW (SSE)
struct Profile {
    std::vector<uint8_t> prof8;
    int segLen8 = 0;
    int len = 0;
    int bias = 0;
};

static void build_profile(const uint8_t* qr, int len, Profile& pr, int bias) {
    int seg = (len + 15) / 16;
    pr.segLen8 = seg; pr.len = len; pr.bias = bias;
    pr.prof8.assign((size_t)NA * seg * 16 + 16, 0);
    // align data pointer to 16 bytes by padding at front if needed
    for (int r = 0; r < NA; ++r) {
        uint8_t* dst = &pr.prof8[(size_t)r * seg * 16];
        for (int i = 0; i < seg; ++i)
            for (int j = 0; j < 16; ++j) {
                int qi = i + j * seg;
                int v = (qi < len) ? (int)SM[r][qr[qi]] + bias : 0;
                if (v < 0) v = 0;
                dst[i * 16 + j] = (uint8_t)v;
            }
    }
}

static int sw_u8(const Profile& pr, const uint8_t* db, int dbLen,
                 int gapO, int gapE, bool* sat,
                 __m128i* H0, __m128i* H1, __m128i* E) {
    const int seg = pr.segLen8;
    const __m128i vZero = _mm_setzero_si128();
    __m128i vGapO = _mm_set1_epi8((char)(uint8_t)gapO);
    __m128i vGapE = _mm_set1_epi8((char)(uint8_t)gapE);
    __m128i vBias = _mm_set1_epi8((char)(uint8_t)pr.bias);
    __m128i vMaxH = vZero;
    for (int i = 0; i < seg; ++i) { H0[i] = vZero; H1[i] = vZero; E[i] = vZero; }
    __m128i* pvHStore = H0; __m128i* pvHLoad = H1;
    const uint8_t* profb = pr.prof8.data();
    for (int j = 0; j < dbLen; ++j) {
        const uint8_t* vPb = profb + (size_t)db[j] * seg * 16;
        __m128i vF = vZero;
        __m128i vH = pvHStore[seg - 1];
        vH = _mm_slli_si128(vH, 1);
        std::swap(pvHStore, pvHLoad);
        for (int i = 0; i < seg; ++i) {
            vH = _mm_adds_epu8(vH, _mm_loadu_si128((const __m128i*)(vPb + i * 16)));
            vH = _mm_subs_epu8(vH, vBias);
            vMaxH = _mm_max_epu8(vMaxH, vH);
            __m128i vE = E[i];
            vH = _mm_max_epu8(vH, vE);
            vH = _mm_max_epu8(vH, vF);
            pvHStore[i] = vH;
            __m128i vT = _mm_subs_epu8(vH, vGapO);
            vE = _mm_subs_epu8(vE, vGapE);
            vE = _mm_max_epu8(vE, vT);
            E[i] = vE;
            vF = _mm_subs_epu8(vF, vGapE);
            vF = _mm_max_epu8(vF, vT);
            vH = pvHLoad[i];
        }
        for (int k = 0; k < 16; ++k) {
            vF = _mm_slli_si128(vF, 1);
            int i = 0;
            for (; i < seg; ++i) {
                __m128i h = pvHStore[i];
                __m128i nh = _mm_max_epu8(h, vF);
                pvHStore[i] = nh;
                vMaxH = _mm_max_epu8(vMaxH, nh);
                __m128i vT = _mm_subs_epu8(nh, vGapO);
                vF = _mm_subs_epu8(vF, vGapE);
                if (_mm_movemask_epi8(_mm_cmpeq_epi8(_mm_subs_epu8(vF, vT), vZero)) == 0xFFFF)
                    break;
            }
            if (i < seg) break;
        }
    }
    uint8_t buf[16];
    _mm_storeu_si128((__m128i*)buf, vMaxH);
    int best = 0;
    for (int i = 0; i < 16; ++i) if (buf[i] > best) best = buf[i];
    *sat = (best >= 255 - pr.bias);
    return best;
}

static int sw_i16(const uint8_t* qr, int qlen, const uint8_t* db, int dbLen,
                  int gapO, int gapE) {
    int seg = (qlen + 7) / 8;
    std::vector<__m128i> prof((size_t)NA * seg);
    for (int r = 0; r < NA; ++r)
        for (int i = 0; i < seg; ++i) {
            int16_t v[8];
            for (int j = 0; j < 8; ++j) {
                int qi = i + j * seg;
                v[j] = (qi < qlen) ? (int16_t)SM[r][qr[qi]] : (int16_t)-30000;
            }
            prof[(size_t)r * seg + i] = _mm_loadu_si128((__m128i*)v);
        }
    std::vector<__m128i> H0(seg), H1(seg), E(seg);
    __m128i vZero = _mm_setzero_si128();
    for (int i = 0; i < seg; ++i) { H0[i] = vZero; H1[i] = vZero; E[i] = vZero; }
    __m128i* pvHStore = H0.data(); __m128i* pvHLoad = H1.data();
    __m128i vGapO = _mm_set1_epi16((short)gapO), vGapE = _mm_set1_epi16((short)gapE);
    __m128i vMaxH = vZero;
    for (int j = 0; j < dbLen; ++j) {
        const __m128i* vP = prof.data() + (size_t)db[j] * seg;
        __m128i vF = vZero;
        __m128i vH = pvHStore[seg - 1];
        vH = _mm_slli_si128(vH, 2);
        std::swap(pvHStore, pvHLoad);
        for (int i = 0; i < seg; ++i) {
            vH = _mm_adds_epi16(vH, vP[i]);
            vMaxH = _mm_max_epi16(vMaxH, vH);
            __m128i vE = E[i];
            vH = _mm_max_epi16(vH, vE);
            vH = _mm_max_epi16(vH, vF);
            vH = _mm_max_epi16(vH, vZero);
            pvHStore[i] = vH;
            __m128i vT = _mm_subs_epi16(vH, vGapO);
            vE = _mm_subs_epi16(vE, vGapE);
            vE = _mm_max_epi16(vE, vT);
            E[i] = vE;
            vF = _mm_subs_epi16(vF, vGapE);
            vF = _mm_max_epi16(vF, vT);
            vH = pvHLoad[i];
        }
        for (int k = 0; k < 8; ++k) {
            vF = _mm_slli_si128(vF, 2);
            int i = 0;
            for (; i < seg; ++i) {
                __m128i h = pvHStore[i];
                __m128i nh = _mm_max_epi16(h, vF);
                pvHStore[i] = nh;
                vMaxH = _mm_max_epi16(vMaxH, nh);
                __m128i vT = _mm_subs_epi16(nh, vGapO);
                vF = _mm_subs_epi16(vF, vGapE);
                if (!_mm_movemask_epi8(_mm_cmpgt_epi16(vF, vT))) break;
            }
            if (i < seg) break;
        }
    }
    int16_t buf[8];
    _mm_storeu_si128((__m128i*)buf, vMaxH);
    int best = 0;
    for (int i = 0; i < 8; ++i) if (buf[i] > best) best = buf[i];
    return best;
}

// ------------------------------------------------------------------ results
struct Hit { uint64_t off; float bits; };
struct QTop {
    std::vector<Hit> h;
    std::atomic<float> thresh{-1e30f};
    std::mutex mu;
};

// ------------------------------------------------------------------ params
struct Params {
    int threads = 8;
    int weight = 0;
    int nshapes = 16;
    int redsize = 10;
    int ungapped_min = 28;
    int xdrop = 16;
    int ungslack = 20;
    int topk = 4000;
    double evalue = 10.0;
    int matrix = 45;
    bool domask = true;
    int maskwin = 14;
    double maskent = 1.05;
    double hitbudget = 1.0e9;
    int gapo = 13, gape = 2;
    bool allpairs = false;
    int cbs = 0;
    int scoremode = 1;
    int calib = 1;
    int profile = 1;
    double prof_incl = 1e-2;
    int prof_max = 40;
    int prof_rescore = 4000;
    double prof_beta = 30.0;
    double evalue1 = 1000.0;
    int prof_iter = 2;
    int prof_calib = 1;
    int prof_calibn = 300;
};
static Params P;
static int getenv_int(const char* k, int d) { const char* v = getenv(k); return v ? atoi(v) : d; }
static double getenv_dbl(const char* k, double d) { const char* v = getenv(k); return v ? atof(v) : d; }

// ------------------------------------------------------------------ scan
struct Chunk { size_t beg, end; };
static QuerySet QS;
static SeedIndex IX;
static std::vector<Profile> PROF;
static std::vector<QTop> TOP;
static Mapped DB;
static std::atomic<size_t> CHUNK_NEXT{0};
static std::vector<Chunk> CHUNKS;
static std::atomic<uint64_t> STAT_SEEDHITS{0}, STAT_UNG{0}, STAT_SW{0}, STAT_NSEQ{0}, STAT_NRES{0};
static double DB_LETTERS = 0, DB_NSEQ = 0;
static std::vector<double> SEARCHSP;
static double EVCUT1 = 10.0;
static int PROGRESS = 0;

static int length_adjustment(double qlen, double dblen, double nseq);
static int length_adj(double qlen, double dblen, double nseq, double lam, double K);
static inline double bits_of(int raw) { return (KA_LAMBDA * raw - log(KA_K)) / M_LN2; }

static std::vector<float> QCOMP;        // 20 freqs per query
static double LAMBDA_U = 0.3176;        // ungapped lambda for the std background
static double LOG2_LAVG2 = 0;
static double LAVG = 200.0;           // log2(Lavg^2 / K)
static std::vector<int> QELL;           // db-wide length adjustment per query

// solve sum_s M[s] exp(lam*s) = 1 for lam > 0 ; s offset by SOFF
enum { SOFF = 8, NSV = 32 };
static double solve_lambda(const double* M) {
    double lo = 0.01, hi = 1.5;
    for (int it = 0; it < 40; ++it) {
        double mid = 0.5 * (lo + hi), f = 0;
        for (int s = 0; s < NSV; ++s) if (M[s] != 0) f += M[s] * exp(mid * (s - SOFF));
        if (f > 1.0) hi = mid; else lo = mid;
    }
    return 0.5 * (lo + hi);
}

static double lambda_for(const float* p, const float* q) {
    double M[NSV] = {0};
    for (int a = 0; a < 20; ++a) {
        if (p[a] <= 0) continue;
        for (int b = 0; b < 20; ++b) {
            if (q[b] <= 0) continue;
            M[SM[a][b] + SOFF] += (double)p[a] * (double)q[b];
        }
    }
    return solve_lambda(M);
}

struct Cand { uint32_t qid; int32_t diag; int32_t ung; int32_t qpos; };

static void scan_worker(int tid) {
    (void)tid;
    std::vector<uint8_t> seq, red, msk;
    std::vector<Cand> cands;
    std::vector<__m128i, std::allocator<__m128i>> H0, H1, EV;
    std::vector<std::pair<uint32_t,int32_t>> hits;
    std::vector<uint32_t> hqpos;
    std::vector<uint32_t> order;
    float tcomp[20];
    for (;;) {
        size_t ci = CHUNK_NEXT.fetch_add(1);
        if (ci >= CHUNKS.size()) break;
        if (PROGRESS && (ci % 64) == 0)
            fprintf(stderr, "[sf] scan chunk %zu/%zu\n", ci, CHUNKS.size());
        const char* p = DB.data + CHUNKS[ci].beg;
        const char* lim = DB.data + CHUNKS[ci].end;
        const char* fend = DB.data + DB.size;
        uint64_t nseq = 0, nres = 0, sh_tot = 0, ung_tot = 0, sw_tot = 0;
        while (p < lim) {
            if (*p != '>') { ++p; continue; }
            size_t hdroff = (size_t)(p - DB.data);
            while (p < fend && *p != '\n') ++p;
            ++p;
            seq.clear();
            while (p < fend && *p != '>') {
                char c = *p++;
                if ((unsigned char)c <= ' ') continue;
                seq.push_back(AACODE[(unsigned char)c]);
            }
            int L = (int)seq.size();
            if (L == 0) continue;
            bool tcomp_done = false;
            nseq++; nres += L;
            red.resize(L);
            for (int i = 0; i < L; ++i) red[i] = RED[seq[i]];
            const uint8_t* mp = nullptr;
            if (P.domask) {
                msk.resize(L);
                mask_lowcomplexity(red.data(), L, msk.data(), P.maskwin, P.maskent);
                mp = msk.data();
            }
            hits.clear(); hqpos.clear();
            if (P.allpairs) {
                cands.clear();
                for (uint32_t qid = 0; qid < (uint32_t)QS.name.size(); ++qid)
                    cands.push_back({qid, 0, 1000, 0});
            } else {
            for (size_t s = 0; s < SHAPES.size(); ++s) {
                const Shape& sh = SHAPES[s];
                if (L < sh.span) continue;
                uint64_t sseed = hash64(0x1234567ULL + s * 0x9e3779b9ULL);
                const int w = sh.w;
                for (int pos = 0; pos + sh.span <= L; ++pos) {
                    if (mp && mp[pos]) continue;
                    uint64_t key = 0; bool ok = true;
                    for (int k = 0; k < w; ++k) {
                        uint8_t c = red[pos + sh.off[k]];
                        if (c >= 16) { ok = false; break; }
                        key = (key << 4) | c;
                    }
                    if (!ok) continue;
                    uint64_t h = hash64(key ^ sseed);
                    uint32_t fp = (uint32_t)(h >> 32) | 1u;
                    size_t slot = (size_t)h & IX.mask;
                    uint64_t ent;
                    while ((ent = IX.tab[slot]) != 0) {
                        if ((uint32_t)(ent >> 32) == fp) {
                            uint32_t g = (uint32_t)ent;
                            uint32_t qid = QS.owner[g];
                            int qpos = (int)(g - QS.off[qid]);
                            hits.push_back(std::make_pair(qid, (int32_t)(qpos - pos)));
                            hqpos.push_back((uint32_t)qpos);
                            sh_tot++;
                        }
                        slot = (slot + 1) & IX.mask;
                    }
                }
            }
            if (hits.empty()) continue;
            order.resize(hits.size());
            for (size_t i = 0; i < order.size(); ++i) order[i] = (uint32_t)i;
            std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) {
                if (hits[a].first != hits[b].first) return hits[a].first < hits[b].first;
                return hits[a].second < hits[b].second;
            });
            cands.clear();
            uint32_t prevq = 0xffffffffu; int32_t prevd = 0;
            for (size_t oi = 0; oi < order.size(); ++oi) {
                uint32_t i = order[oi];
                uint32_t qid = hits[i].first; int32_t d = hits[i].second;
                if (qid == prevq && d - prevd <= 1) continue;
                prevq = qid; prevd = d;
                int qpos = (int)hqpos[i];
                int tpos = qpos - d;
                const uint8_t* qr = &QS.res[QS.off[qid]];
                int ql = (int)QS.len[qid];
                int score = 0, best = 0, i2 = 0;
                while (qpos + i2 < ql && tpos + i2 < L) {
                    score += SM[qr[qpos + i2]][seq[tpos + i2]];
                    if (score > best) best = score;
                    else if (score < best - P.xdrop) break;
                    ++i2;
                }
                int rightbest = best;
                score = 0; best = 0; i2 = 1;
                while (qpos - i2 >= 0 && tpos - i2 >= 0) {
                    score += SM[qr[qpos - i2]][seq[tpos - i2]];
                    if (score > best) best = score;
                    else if (score < best - P.xdrop) break;
                    ++i2;
                }
                int tot = rightbest + best;
                ung_tot++;
                if (tot >= P.ungapped_min) cands.push_back({qid, d, tot, qpos});
            }
            if (cands.empty()) continue;
            std::sort(cands.begin(), cands.end(), [](const Cand& a, const Cand& b) {
                if (a.qid != b.qid) return a.qid < b.qid;
                return a.ung > b.ung;
            });
            }
            for (size_t i = 0; i < cands.size(); ++i) {
                if (i && cands[i].qid == cands[i - 1].qid) continue;
                uint32_t qid = cands[i].qid;
                float th = TOP[qid].thresh.load(std::memory_order_relaxed);
                const Profile& pr = PROF[qid];
                if (pr.segLen8 == 0) continue;
                // cheap upper bound from the ungapped score: skip the gapped
                // alignment when it cannot reach this query's current K-th best
                if (th > -1e29f) {
                    int ellq = length_adj((double)QS.len[qid], (double)L, 1.0,
                                          KA_LAMBDA, KA_K);
                    double mq = (double)QS.len[qid] - ellq; if (mq < 1) mq = 1;
                    double nq2 = (double)L - ellq; if (nq2 < 1) nq2 = 1;
                    double best_b = KA_LAMBDA * (cands[i].ung + P.ungslack) / M_LN2
                                    - log2(mq * nq2) + LOG2_LAVG2;
                    if (best_b <= (double)th) continue;
                }
                if ((int)H0.size() < pr.segLen8) {
                    H0.resize(pr.segLen8); H1.resize(pr.segLen8); EV.resize(pr.segLen8);
                }
                bool sat = false;
                int raw = sw_u8(pr, seq.data(), L, P.gapo, P.gape, &sat,
                                H0.data(), H1.data(), EV.data());
                if (sat) raw = sw_i16(&QS.res[QS.off[qid]], (int)QS.len[qid],
                                     seq.data(), L, P.gapo, P.gape);
                sw_tot++;
                double sc = raw;
                if (P.cbs) {
                    if (!tcomp_done) {
                        for (int a = 0; a < 20; ++a) tcomp[a] = 0;
                        int tn = 0;
                        for (int a = 0; a < L; ++a) if (seq[a] < 20) { tcomp[seq[a]] += 1.0f; tn++; }
                        if (tn > 0) for (int a = 0; a < 20; ++a) tcomp[a] /= (float)tn;
                        tcomp_done = true;
                    }
                    double lam = lambda_for(&QCOMP[(size_t)qid * 20], tcomp);
                    double f = lam / LAMBDA_U;
                    if (f > 1.0) f = 1.0;
                    if (f < 0.5) f = 0.5;
                    sc = raw * f;
                }
                double b, ev;
                if (P.scoremode == 1) {
                    int ell = length_adjustment((double)QS.len[qid], (double)L, 1.0);
                    double m = (double)QS.len[qid] - ell; if (m < 1) m = 1;
                    double n = (double)L - ell; if (n < 1) n = 1;
                    double R = KA_LAMBDA * sc / M_LN2 - log2(m * n);
                    b = R + LOG2_LAVG2;
                    ev = DB_NSEQ * KA_K * pow(2.0, -R);
                } else {
                    b = (KA_LAMBDA * sc - log(KA_K)) / M_LN2;
                    ev = SEARCHSP[qid] * pow(2.0, -b);
                }
                if (ev > EVCUT1) continue;
                if ((float)b <= th) continue;
                QTop& t = TOP[qid];
                {
                    std::lock_guard<std::mutex> lk(t.mu);
                    if ((int)t.h.size() < P.topk) {
                        t.h.push_back({hdroff, (float)b});
                        if ((int)t.h.size() == P.topk) {
                            std::make_heap(t.h.begin(), t.h.end(),
                                [](const Hit& a, const Hit& c) { return a.bits > c.bits; });
                            t.thresh.store(t.h.front().bits, std::memory_order_relaxed);
                        }
                    } else if ((float)b > t.h.front().bits) {
                        std::pop_heap(t.h.begin(), t.h.end(),
                            [](const Hit& a, const Hit& c) { return a.bits > c.bits; });
                        t.h.back() = {hdroff, (float)b};
                        std::push_heap(t.h.begin(), t.h.end(),
                            [](const Hit& a, const Hit& c) { return a.bits > c.bits; });
                        t.thresh.store(t.h.front().bits, std::memory_order_relaxed);
                    }
                }
            }
        }
        STAT_NSEQ += nseq; STAT_NRES += nres; STAT_SEEDHITS += sh_tot;
        STAT_UNG += ung_tot; STAT_SW += sw_tot;
    }
}

static void prepare_db(const char* path, int nchunks) {
    DB = map_file(path);
    size_t sz = DB.size;
    size_t step = sz / nchunks + 1;
    CHUNKS.clear();
    size_t pos = 0;
    while (pos < sz) {
        size_t beg = pos;
        size_t want = pos + step;
        if (want >= sz) { CHUNKS.push_back({beg, sz}); break; }
        size_t e = want;
        while (e < sz && !(DB.data[e] == '>' && (e == 0 || DB.data[e - 1] == '\n'))) ++e;
        CHUNKS.push_back({beg, e});
        pos = e;
    }
}

static void count_db(int threads) {
    std::vector<std::thread> th;
    std::atomic<size_t> idx{0};
    std::atomic<uint64_t> nseq{0}, nres{0};
    size_t n = CHUNKS.size();
    for (int t = 0; t < threads; ++t) th.emplace_back([&]() {
        uint64_t ls = 0, lr = 0;
        for (;;) {
            size_t i = idx.fetch_add(1);
            if (i >= n) break;
            const char* p = DB.data + CHUNKS[i].beg;
            const char* e = DB.data + CHUNKS[i].end;
            bool inhdr = false;
            while (p < e) {
                char c = *p++;
                if (c == '>') { ls++; inhdr = true; }
                else if (c == '\n') inhdr = false;
                else if (!inhdr && (unsigned char)c > ' ') lr++;
            }
        }
        nseq += ls; nres += lr;
    });
    for (auto& x : th) x.join();
    DB_NSEQ = (double)nseq.load();
    DB_LETTERS = (double)nres.load();
}

static int length_adj(double qlen, double dblen, double nseq, double lam, double K) {
    double ell = 0, ell_next = 0;
    double a = KA_ALPHA / lam, b = KA_BETA;
    for (int i = 0; i < 20; ++i) {
        double m = qlen - ell_next, n = dblen - nseq * ell_next;
        if (m < 1 || n < 1) break;
        ell = ell_next;
        double v = a * log(K * m * n) + b;
        if (v < 0) v = 0;
        ell_next = v;
        if (fabs(ell_next - ell) < 1.0) break;
    }
    int r = (int)ell_next;
    if (r < 0) r = 0;
    return r;
}

static int length_adjustment(double qlen, double dblen, double nseq) {
    return length_adj(qlen, dblen, nseq, KA_LAMBDA, KA_K);
}


// ---------------------------------------------------- empirical lambda/K fit
// Shuffled real sequences keep the composition; the local-alignment score of
// unrelated pairs follows a Gumbel law, so lambda and K can be fitted from
// moments of the shuffled score distribution for whatever matrix / gap costs
// are in use.
static uint64_t rng_s = 0x243F6A8885A308D3ULL;
static inline uint64_t xrand() {
    rng_s ^= rng_s << 13; rng_s ^= rng_s >> 7; rng_s ^= rng_s << 17; return rng_s;
}

static int CALIB_LC = 150;
static std::vector<std::vector<uint8_t>> CAL_POOL;

static void collect_db_samples(int want, std::vector<std::vector<uint8_t>>& out) {
    size_t sz = DB.size;
    for (int k = 0; k < want; ++k) {
        size_t at = (size_t)((double)k / want * (double)sz);
        size_t e = at;
        while (e < sz && !(DB.data[e] == '>' && (e == 0 || DB.data[e - 1] == '\n'))) ++e;
        if (e >= sz) break;
        const char* p = DB.data + e;
        const char* fend = DB.data + sz;
        while (p < fend && *p != '\n') ++p;
        ++p;
        std::vector<uint8_t> v;
        while (p < fend && *p != '>') {
            char c = *p++;
            if ((unsigned char)c <= ' ') continue;
            v.push_back(AACODE[(unsigned char)c]);
        }
        if ((int)v.size() < CALIB_LC) continue;
        for (size_t i = v.size(); i > 1; --i) std::swap(v[i - 1], v[xrand() % i]);
        v.resize(CALIB_LC);
        out.push_back(std::move(v));
    }
}

// Fit lambda and K from the Gumbel moments of shuffled same-length pairs.
static void calibrate(int npairs, int verbose) {
    double lavg = DB_LETTERS / (DB_NSEQ > 0 ? DB_NSEQ : 1.0);
    CALIB_LC = (int)lavg;
    if (CALIB_LC > 300) CALIB_LC = 300;
    if (CALIB_LC < 60) CALIB_LC = 60;
    std::vector<std::vector<uint8_t>> dbs, qs;
    collect_db_samples(400, dbs);
    if (dbs.size() < 10) { CALIB_LC = 60; dbs.clear(); collect_db_samples(400, dbs); }
    if (dbs.size() < 10) return;
    int nq = (int)QS.name.size();
    for (int k = 0; k < 400 && (int)qs.size() < 200; ++k) {
        int i = (int)(xrand() % (uint64_t)nq);
        if ((int)QS.len[i] < CALIB_LC) continue;
        std::vector<uint8_t> v(&QS.res[QS.off[i]], &QS.res[QS.off[i]] + QS.len[i]);
        for (size_t j = v.size(); j > 1; --j) std::swap(v[j - 1], v[xrand() % j]);
        v.resize(CALIB_LC);
        qs.push_back(std::move(v));
    }
    if (qs.size() < 5) {   // queries shorter than the db average: shuffle db samples
        for (size_t i = 0; i < dbs.size() && qs.size() < 50; i += 2) qs.push_back(dbs[i]);
    }
    if (qs.empty()) return;
    std::vector<Profile> qp(qs.size());
    int bias = -SM_MIN;
    for (size_t i = 0; i < qs.size(); ++i)
        build_profile(qs[i].data(), (int)qs[i].size(), qp[i], bias);
    size_t maxseg = 0;
    for (size_t i = 0; i < qs.size(); ++i) maxseg = std::max(maxseg, (size_t)qp[i].segLen8);
    std::vector<__m128i> H0(maxseg), H1(maxseg), EE(maxseg);
    std::vector<double> sc;
    sc.reserve(npairs);
    for (int k = 0; k < npairs; ++k) {
        size_t i = xrand() % qs.size(), j = xrand() % dbs.size();
        bool sat = false;
        int raw = sw_u8(qp[i], dbs[j].data(), (int)dbs[j].size(), P.gapo, P.gape,
                        &sat, H0.data(), H1.data(), EE.data());
        if (sat) continue;
        sc.push_back((double)raw);
    }
    if (sc.size() < 200) return;
    double sum = 0, sum2 = 0;
    for (double v : sc) { sum += v; sum2 += v * v; }
    double n = (double)sc.size();
    double mean = sum / n, var = sum2 / n - mean * mean;
    if (var <= 1e-6) return;
    double sd = sqrt(var);
    double lam = 3.14159265358979 / (sd * sqrt(6.0));
    if (!(lam > 0.05 && lam < 1.5)) return;
    double u = mean - 0.5772156649 / lam;
    // u = ln(K m' n') / lam  with m' = n' = CALIB_LC - ell
    double K = 0;
    KA_LAMBDA = lam;
    for (int it = 0; it < 10; ++it) {
        int ell = length_adjustment((double)CALIB_LC, (double)CALIB_LC, 1.0);
        double m = CALIB_LC - ell; if (m < 1) m = 1;
        K = exp(lam * u) / (m * m);
        if (!(K > 1e-8 && K < 10)) { K = KA_K; break; }
        KA_K = K;
    }
    KA_LAMBDA = lam; KA_K = K;
    CAL_POOL = dbs;
    if (verbose) fprintf(stderr, "[sf] calibrated lambda=%.4f K=%.5f (Lc=%d, mean=%.2f sd=%.2f, %zu pairs)\n",
                         lam, K, CALIB_LC, mean, sd, sc.size());
}


// ================================================================= profiles
// Second pass: build a PSSM per query from its own significant first-pass
// hits (Henikoff position-based weights + BLOSUM-derived pseudocounts),
// rescale it to the standard lambda, and rescore the first-pass candidate
// list with it.  No second database scan: the candidate targets are read
// back from the mmaped FASTA by their record offset.

struct DbRec { std::vector<uint8_t> res; };

static void read_record(size_t hdroff, std::vector<uint8_t>& out) {
    const char* p = DB.data + hdroff;
    const char* fend = DB.data + DB.size;
    while (p < fend && *p != '\n') ++p;
    ++p;
    out.clear();
    while (p < fend && *p != '>') {
        char c = *p++;
        if ((unsigned char)c <= ' ') continue;
        out.push_back(AACODE[(unsigned char)c]);
    }
}

// full Smith-Waterman with traceback; returns the best score and fills
// qcol/tres with the aligned (query position, target residue) pairs.
static int sw_traceback(const uint8_t* q, int ql, const uint8_t* t, int tl,
                        int gapo, int gape,
                        std::vector<int>& qcol, std::vector<uint8_t>& tres,
                        std::vector<int32_t>& Hbuf, std::vector<int32_t>& Ebuf,
                        std::vector<uint8_t>& dir) {
    // dir: 0 stop, 1 diag, 2 up(query gap -> target insert), 3 left(target gap)
    Hbuf.assign((size_t)(ql + 1) * 2, 0);
    Ebuf.assign((size_t)(ql + 1), -1000000);
    dir.assign((size_t)(ql + 1) * (size_t)(tl + 1), 0);
    int best = 0, bi = 0, bj = 0;
    for (int j = 1; j <= tl; ++j) {
        int32_t* Hprev = &Hbuf[(size_t)((j - 1) & 1) * (ql + 1)];
        int32_t* Hcur = &Hbuf[(size_t)(j & 1) * (ql + 1)];
        Hcur[0] = 0;
        int32_t F = -1000000;
        for (int i = 1; i <= ql; ++i) {
            int32_t diag = Hprev[i - 1] + SM[q[i - 1]][t[j - 1]];
            int32_t& E = Ebuf[i];
            E = std::max(E - gape, Hprev[i] - gapo - gape);   // gap in query
            F = std::max(F - gape, Hcur[i - 1] - gapo - gape); // gap in target
            int32_t v = diag;
            uint8_t d = 1;
            if (E > v) { v = E; d = 2; }
            if (F > v) { v = F; d = 3; }
            if (v <= 0) { v = 0; d = 0; }
            Hcur[i] = v;
            dir[(size_t)j * (ql + 1) + i] = d;
            if (v > best) { best = v; bi = i; bj = j; }
        }
    }
    qcol.clear(); tres.clear();
    int i = bi, j = bj;
    while (i > 0 && j > 0) {
        uint8_t d = dir[(size_t)j * (ql + 1) + i];
        if (d == 0) break;
        if (d == 1) { qcol.push_back(i - 1); tres.push_back(t[j - 1]); --i; --j; }
        else if (d == 2) { --j; }   // residue inserted relative to the query
        else { --i; }               // gap in the target
    }
    return best;
}

// target frequency ratios q(a|b) from the matrix and the background
static double QCOND[20][20];
static void init_qcond() {
    for (int b = 0; b < 20; ++b) {
        double sum = 0;
        for (int a = 0; a < 20; ++a) {
            double v = BGF_ORD[a] * exp(LAMBDA_U * SM[a][b]);
            QCOND[a][b] = v;
            sum += v;
        }
        for (int a = 0; a < 20; ++a) QCOND[a][b] /= (sum > 0 ? sum : 1.0);
    }
}

struct PssmWork {
    std::vector<int> qcol;
    std::vector<uint8_t> tres;
    std::vector<int32_t> Hb, Eb;
    std::vector<uint8_t> dir;
    std::vector<uint8_t> tseq;
    std::vector<float> cnt;      // ql*20 weighted counts
    std::vector<float> wsum;     // ql  total weight per column
    std::vector<int8_t> pssm;    // ql*21
    std::vector<std::pair<std::vector<int>, std::vector<uint8_t>>> aln;
};

static int PSSM_BIAS = 16;

// returns false if no alignment could be used
static bool build_pssm(uint32_t qid, const std::vector<Hit>& hits, PssmWork& W,
                       double incl_e, int maxseq, double pseudo) {
    const uint8_t* q = &QS.res[QS.off[qid]];
    int ql = (int)QS.len[qid];
    W.aln.clear();
    // the query itself is always the master sequence
    {
        std::vector<int> c(ql); std::vector<uint8_t> r(ql);
        for (int i = 0; i < ql; ++i) { c[i] = i; r[i] = q[i]; }
        W.aln.emplace_back(std::move(c), std::move(r));
    }
    for (size_t k = 0; k < hits.size() && (int)W.aln.size() < maxseq; ++k) {
        double ev = DB_NSEQ * KA_K * pow(2.0, -((double)hits[k].bits - LOG2_LAVG2));
        if (ev > incl_e) break;
        read_record(hits[k].off, W.tseq);
        if (W.tseq.empty()) continue;
        sw_traceback(q, ql, W.tseq.data(), (int)W.tseq.size(), P.gapo, P.gape,
                     W.qcol, W.tres, W.Hb, W.Eb, W.dir);
        if (W.qcol.size() < 10) continue;
        W.aln.emplace_back(W.qcol, W.tres);
    }
    int nseq = (int)W.aln.size();
    // Henikoff position-based sequence weights
    std::vector<float> wt(nseq, 0.0f);
    {
        std::vector<int> col(21);
        std::vector<std::vector<int>> colcnt(ql, std::vector<int>());
        // counts per column
        std::vector<std::array<uint16_t, 21>> cc(ql);
        for (int i = 0; i < ql; ++i) cc[i].fill(0);
        for (int sq = 0; sq < nseq; ++sq) {
            const std::vector<int>& c = W.aln[sq].first;
            const std::vector<uint8_t>& r = W.aln[sq].second;
            for (size_t k = 0; k < c.size(); ++k)
                if (r[k] < 20) cc[c[k]][r[k]]++;
        }
        std::vector<int> ndist(ql, 0), ntot(ql, 0);
        for (int i = 0; i < ql; ++i) {
            int d = 0, tt = 0;
            for (int a = 0; a < 20; ++a) if (cc[i][a]) { d++; tt += cc[i][a]; }
            ndist[i] = d; ntot[i] = tt;
        }
        for (int sq = 0; sq < nseq; ++sq) {
            const std::vector<int>& c = W.aln[sq].first;
            const std::vector<uint8_t>& r = W.aln[sq].second;
            double w = 0; int used = 0;
            for (size_t k = 0; k < c.size(); ++k) {
                if (r[k] >= 20) continue;
                int i = c[k];
                if (ndist[i] <= 1) continue;
                w += 1.0 / ((double)ndist[i] * (double)cc[i][r[k]]);
                used++;
            }
            wt[sq] = (float)(used > 0 ? w / used : 1.0 / nseq);
            if (!(wt[sq] > 0)) wt[sq] = 1e-6f;
        }
        double tot = 0;
        for (int sq = 0; sq < nseq; ++sq) tot += wt[sq];
        for (int sq = 0; sq < nseq; ++sq) wt[sq] = (float)(wt[sq] / tot);
        (void)col; (void)colcnt;
    }
    // weighted counts
    W.cnt.assign((size_t)ql * 20, 0.0f);
    W.wsum.assign(ql, 0.0f);
    std::vector<float> nobs(ql, 0.0f);
    std::vector<std::array<uint16_t, 21>> cc2(ql);
    for (int i = 0; i < ql; ++i) cc2[i].fill(0);
    for (int sq = 0; sq < nseq; ++sq) {
        const std::vector<int>& c = W.aln[sq].first;
        const std::vector<uint8_t>& r = W.aln[sq].second;
        for (size_t k = 0; k < c.size(); ++k) {
            if (r[k] >= 20) continue;
            W.cnt[(size_t)c[k] * 20 + r[k]] += wt[sq];
            W.wsum[c[k]] += wt[sq];
            cc2[c[k]][r[k]]++;
        }
    }
    // effective number of independent observations per column: distinct types
    for (int i = 0; i < ql; ++i) {
        int d = 0;
        for (int a = 0; a < 20; ++a) if (cc2[i][a]) d++;
        nobs[i] = (float)d;
    }
    // PSSM in units of the matrix (1/LAMBDA_U nats)
    W.pssm.assign((size_t)ql * NA, 0);
    double lam_sum_num = 0;
    std::vector<double> raw((size_t)ql * 20);
    for (int i = 0; i < ql; ++i) {
        double f[20], g[20];
        double ws = W.wsum[i];
        if (ws <= 0) {
            for (int a = 0; a < 20; ++a) raw[(size_t)i * 20 + a] = SM[a][q[i]];
            continue;
        }
        for (int a = 0; a < 20; ++a) f[a] = W.cnt[(size_t)i * 20 + a] / ws;
        for (int a = 0; a < 20; ++a) {
            double v = 0;
            for (int b = 0; b < 20; ++b) if (f[b] > 0) v += f[b] * QCOND[a][b];
            g[a] = v;
        }
        double alpha = nobs[i] > 1 ? (nobs[i] - 1) : 0.0;
        double beta = pseudo;
        double den = alpha + beta;
        for (int a = 0; a < 20; ++a) {
            double Q = (alpha * f[a] + beta * g[a]) / den;
            if (Q < 1e-9) Q = 1e-9;
            raw[(size_t)i * 20 + a] = log(Q / BGF_ORD[a]) / LAMBDA_U;
        }
    }
    (void)lam_sum_num;
    // rescale so the PSSM's own ungapped lambda equals LAMBDA_U
    {
        double M[NSV] = {0};
        // distribution of score values under the background, averaged over columns
        // solve for lam with a dense scan instead of bucketing (scores are real)
        double lo = 0.02, hi = 2.0;
        for (int it = 0; it < 50; ++it) {
            double mid = 0.5 * (lo + hi), fsum = 0;
            for (int i = 0; i < ql; ++i)
                for (int a = 0; a < 20; ++a)
                    fsum += BGF_ORD[a] * exp(mid * raw[(size_t)i * 20 + a]);
            fsum /= (double)ql;
            if (fsum > 1.0) hi = mid; else lo = mid;
        }
        double lam_p = 0.5 * (lo + hi);
        double c = lam_p / LAMBDA_U;
        if (!(c > 0.2 && c < 5.0)) c = 1.0;
        (void)M;
        for (int i = 0; i < ql; ++i)
            for (int a = 0; a < 20; ++a) {
                double v = raw[(size_t)i * 20 + a] * c;
                int iv = (int)lround(v);
                if (iv < -PSSM_BIAS) iv = -PSSM_BIAS;
                if (iv > 100) iv = 100;
                W.pssm[(size_t)i * NA + a] = (int8_t)iv;
            }
    }
    for (int i = 0; i < ql; ++i) W.pssm[(size_t)i * NA + 20] = -1;  // X column
    return nseq > 1;
}

static void build_profile_pssm(const int8_t* pssm, int len, Profile& pr, int bias) {
    int seg = (len + 15) / 16;
    pr.segLen8 = seg; pr.len = len; pr.bias = bias;
    pr.prof8.assign((size_t)NA * seg * 16 + 16, 0);
    for (int r = 0; r < NA; ++r) {
        uint8_t* dst = &pr.prof8[(size_t)r * seg * 16];
        for (int i = 0; i < seg; ++i)
            for (int j = 0; j < 16; ++j) {
                int qi = i + j * seg;
                int v = (qi < len) ? (int)pssm[(size_t)qi * NA + r] + bias : 0;
                if (v < 0) v = 0;
                if (v > 255) v = 255;
                dst[i * 16 + j] = (uint8_t)v;
            }
    }
}

static std::vector<float> QLOG2C;   // per-query log2(Lavg^2/K_q)
static std::vector<float> QLAMBDA;
static std::atomic<size_t> PROF_NEXT{0};
static std::atomic<uint64_t> STAT_PROFQ{0}, STAT_PROFALN{0};

static void profile_worker() {
    PssmWork W;
    Profile pr;
    std::vector<uint8_t> tseq;
    std::vector<__m128i> H0, H1, EE;
    std::vector<Hit> newh;
    for (;;) {
        size_t qi = PROF_NEXT.fetch_add(1);
        if (qi >= QS.name.size()) break;
        std::vector<Hit>& h = TOP[qi].h;
        if (h.empty()) continue;
        std::sort(h.begin(), h.end(), [](const Hit& a, const Hit& b) { return a.bits > b.bits; });
        for (int iter = 0; iter < P.prof_iter; ++iter) {
        if (!build_pssm((uint32_t)qi, h, W, P.prof_incl, P.prof_max, P.prof_beta))
            break;
        int ql = (int)QS.len[qi];
        build_profile_pssm(W.pssm.data(), ql, pr, PSSM_BIAS);
        if ((int)H0.size() < pr.segLen8) { H0.resize(pr.segLen8); H1.resize(pr.segLen8); EE.resize(pr.segLen8); }
        // calibrate this PSSM's own lambda/K on the shuffled sample pool
        double lamq = KA_LAMBDA, Kq = KA_K;
        if (P.prof_calib && CAL_POOL.size() >= 20) {
            int ns = (int)CAL_POOL.size();
            if (ns > P.prof_calibn) ns = P.prof_calibn;
            double sum = 0, sum2 = 0; int cnt = 0;
            for (int k = 0; k < ns; ++k) {
                bool st = false;
                int rs = sw_u8(pr, CAL_POOL[k].data(), (int)CAL_POOL[k].size(),
                               P.gapo, P.gape, &st, H0.data(), H1.data(), EE.data());
                if (st) continue;
                sum += rs; sum2 += (double)rs * rs; cnt++;
            }
            if (cnt >= 20) {
                double mean = sum / cnt, var = sum2 / cnt - mean * mean;
                if (var > 1e-6) {
                    double sd = sqrt(var);
                    double lp = 3.14159265358979 / (sd * sqrt(6.0));
                    if (lp > 0.05 && lp < 1.5) {
                        double u = mean - 0.5772156649 / lp;
                        int ell = length_adj((double)ql, (double)CALIB_LC, 1.0, lp, KA_K);
                        double m = ql - ell; if (m < 1) m = 1;
                        double n2 = CALIB_LC - ell; if (n2 < 1) n2 = 1;
                        double kk = exp(lp * u) / (m * n2);
                        if (kk > 1e-8 && kk < 10) { lamq = lp; Kq = kk; }
                    }
                }
            }
        }
        double log2c = log2(LAVG * LAVG / Kq);
        QLOG2C[qi] = (float)log2c; QLAMBDA[qi] = (float)lamq;
        newh.clear();
        size_t lim = h.size();
        if ((int)lim > P.prof_rescore) lim = P.prof_rescore;
        for (size_t k = 0; k < lim; ++k) {
            read_record(h[k].off, tseq);
            int L = (int)tseq.size();
            if (L == 0) continue;
            bool sat = false;
            int raw = sw_u8(pr, tseq.data(), L, P.gapo, P.gape, &sat,
                            H0.data(), H1.data(), EE.data());
            if (sat) raw = 250;
            int ell = length_adj((double)ql, (double)L, 1.0, lamq, Kq);
            double m = (double)ql - ell; if (m < 1) m = 1;
            double n = (double)L - ell; if (n < 1) n = 1;
            double R = lamq * raw / M_LN2 - log2(m * n);
            double b = R + log2c;
            newh.push_back({h[k].off, (float)b});
            STAT_PROFALN++;
        }
        std::sort(newh.begin(), newh.end(), [](const Hit& a, const Hit& b) { return a.bits > b.bits; });
        h.swap(newh);
        STAT_PROFQ++;
        }
    }
}

int main(int argc, char** argv) {
    if (argc < 4) {
        fprintf(stderr, "usage: %s queries.faa db.faa out.tsv [threads]\n", argv[0]);
        return 2;
    }
    const char* qpath = argv[1];
    const char* dpath = argv[2];
    const char* opath = argv[3];
    P.threads = argc > 4 ? atoi(argv[4]) : 8;
    if (P.threads < 1) P.threads = 1;

    P.weight       = getenv_int("SF_WEIGHT", P.weight);
    P.nshapes      = getenv_int("SF_SHAPES", P.nshapes);
    P.redsize      = getenv_int("SF_RED", P.redsize);
    P.ungapped_min = getenv_int("SF_UNG", P.ungapped_min);
    P.xdrop        = getenv_int("SF_XDROP", P.xdrop);
    P.ungslack     = getenv_int("SF_UNGSLACK", P.ungslack);
    P.topk         = getenv_int("SF_TOPK", P.topk);
    P.evalue       = getenv_dbl("SF_EVALUE", P.evalue);
    P.matrix       = getenv_int("SF_MATRIX", P.matrix);
    P.domask       = getenv_int("SF_MASK", P.domask ? 1 : 0) != 0;
    P.maskent      = getenv_dbl("SF_MASKENT", P.maskent);
    P.maskwin      = getenv_int("SF_MASKWIN", P.maskwin);
    P.hitbudget    = getenv_dbl("SF_BUDGET", P.hitbudget);
    P.gapo         = getenv_int("SF_GAPO", P.gapo);
    P.gape         = getenv_int("SF_GAPE", P.gape);
    P.allpairs     = getenv_int("SF_ALLPAIRS", 0) != 0;
    P.cbs          = getenv_int("SF_CBS", P.cbs);
    P.scoremode    = getenv_int("SF_SCORE", P.scoremode);
    P.calib        = getenv_int("SF_CALIB", P.calib);
    P.profile      = getenv_int("SF_PROFILE", P.profile);
    P.prof_incl    = getenv_dbl("SF_PINCL", P.prof_incl);
    P.prof_max     = getenv_int("SF_PMAX", P.prof_max);
    P.prof_rescore = getenv_int("SF_PRESCORE", P.prof_rescore);
    P.prof_beta    = getenv_dbl("SF_PBETA", P.prof_beta);
    P.evalue1      = getenv_dbl("SF_EVALUE1", P.evalue1);
    P.prof_iter    = getenv_int("SF_PITER", P.prof_iter);
    P.prof_calib   = getenv_int("SF_PCALIB", P.prof_calib);
    P.prof_calibn  = getenv_int("SF_PCALIBN", P.prof_calibn);
    int verbose    = getenv_int("SF_VERBOSE", 0);
    PROGRESS = verbose;

    init_codes();
    if (P.matrix == 45) {
        memcpy(SM, B45, sizeof(SM));
        SM_MIN = -5;
        KA_LAMBDA = 0.199; KA_K = 0.040; KA_H = 0.17; KA_ALPHA = 2.4; KA_BETA = -23.0;
        if (P.gapo == 13 && P.gape == 3) { KA_LAMBDA = 0.207; KA_K = 0.049; }
    } else {
        memcpy(SM, B62, sizeof(SM));
        SM_MIN = -4;
        if (P.gapo == 11 && P.gape == 1) { KA_LAMBDA = 0.267; KA_K = 0.041; KA_H = 0.14; KA_ALPHA = 1.9; KA_BETA = -30.0; }
        else if (P.gapo == 9 && P.gape == 1) { KA_LAMBDA = 0.231; KA_K = 0.0568; KA_H = 0.0919; KA_ALPHA = 3.00; KA_BETA = -40.0; }
        else if (P.gapo == 10 && P.gape == 1) { KA_LAMBDA = 0.257; KA_K = 0.0463; KA_H = 0.11; KA_ALPHA = 2.26; KA_BETA = -34.0; }
        else if (P.gapo == 13 && P.gape == 1) { KA_LAMBDA = 0.292; KA_K = 0.0410; KA_H = 0.18; KA_ALPHA = 1.55; KA_BETA = -22.0; }
        else if (P.gapo == 11 && P.gape == 2) { KA_LAMBDA = 0.297; KA_K = 0.082; KA_H = 0.27; KA_ALPHA = 1.1; KA_BETA = -10.0; }
    }
    init_reduced(P.redsize);

    load_queries(qpath, QS);
    if (QS.name.empty()) { fprintf(stderr, "no queries\n"); return 2; }
    QS.mask.assign(QS.res.size(), 0);
    if (P.domask)
        for (size_t i = 0; i < QS.len.size(); ++i)
            mask_lowcomplexity(&QS.red[QS.off[i]], (int)QS.len[i], &QS.mask[QS.off[i]],
                               P.maskwin, P.maskent);

    prepare_db(dpath, std::max(P.threads * 64, 256));
    count_db(P.threads);
    if (verbose) fprintf(stderr, "[sf] db %.0f seqs / %.0f letters; q %zu / %zu letters\n",
                         DB_NSEQ, DB_LETTERS, QS.name.size(), QS.total);

    if (P.weight == 0) {
        double f[16] = {0}, tot = 0;
        for (size_t i = 0; i < QS.red.size(); ++i) if (QS.red[i] < 16) { f[QS.red[i]]++; tot++; }
        double p2 = 0;
        for (int i = 0; i < 16; ++i) { double pr = f[i] / tot; p2 += pr * pr; }
        double pairs = (double)QS.total * DB_LETTERS;
        int w = 7;
        for (w = 7; w < 14; ++w)
            if (pairs * pow(p2, w) * P.nshapes <= P.hitbudget) break;
        P.weight = w;
        if (verbose) fprintf(stderr, "[sf] p2=%.4f weight=%d\n", p2, w);
    }
    set_shapes(P.weight, P.nshapes);

    build_index(QS, IX, 0.5, P.domask);
    if (verbose) fprintf(stderr, "[sf] index %zu entries / %zu slots (%zu MB)\n",
                         IX.nentries, IX.nslots, (IX.nslots * 8) >> 20);

    int bias = -SM_MIN;
    PROF.resize(QS.name.size());
    {
        std::atomic<size_t> idx{0};
        std::vector<std::thread> th;
        for (int t = 0; t < P.threads; ++t) th.emplace_back([&]() {
            for (;;) {
                size_t i = idx.fetch_add(1);
                if (i >= PROF.size()) break;
                build_profile(&QS.res[QS.off[i]], (int)QS.len[i], PROF[i], bias);
            }
        });
        for (auto& x : th) x.join();
    }

    // composition statistics
    {
        float bg[20];
        for (int a = 0; a < 20; ++a) bg[a] = (float)BGF_ORD[a];
        LAMBDA_U = lambda_for(bg, bg);
        QCOMP.assign(QS.name.size() * 20, 0.0f);
        for (size_t i = 0; i < QS.name.size(); ++i) {
            int n = 0;
            for (uint32_t j = 0; j < QS.len[i]; ++j) {
                uint8_t c = QS.res[QS.off[i] + j];
                if (c < 20) { QCOMP[i * 20 + c] += 1.0f; n++; }
            }
            if (n) for (int a = 0; a < 20; ++a) QCOMP[i * 20 + a] /= (float)n;
        }
        double lavg = DB_LETTERS / (DB_NSEQ > 0 ? DB_NSEQ : 1.0);
        LAVG = lavg;
        LOG2_LAVG2 = log2(lavg * lavg / KA_K);
        if (verbose) fprintf(stderr, "[sf] lambda_u=%.4f lavg=%.1f\n", LAMBDA_U, lavg);
    }
    if (P.calib) {
        calibrate(getenv_int("SF_CALIBN", 6000), verbose);
        double lavg = DB_LETTERS / (DB_NSEQ > 0 ? DB_NSEQ : 1.0);
        LOG2_LAVG2 = log2(lavg * lavg / KA_K);
    }
    QELL.resize(QS.name.size());
    SEARCHSP.resize(QS.name.size());
    for (size_t i = 0; i < QS.name.size(); ++i) {
        int ell = length_adjustment((double)QS.len[i], DB_LETTERS, DB_NSEQ);
        double m = (double)QS.len[i] - ell; if (m < 1) m = 1;
        double n = DB_LETTERS - DB_NSEQ * ell; if (n < 1) n = DB_LETTERS;
        SEARCHSP[i] = KA_K * m * n;
        QELL[i] = ell;
    }

    EVCUT1 = P.profile ? std::max(P.evalue1, P.evalue) : P.evalue;
    TOP = std::vector<QTop>(QS.name.size());

    madvise((void*)DB.data, DB.size, MADV_SEQUENTIAL);
    CHUNK_NEXT.store(0);
    {
        std::vector<std::thread> th;
        for (int t = 0; t < P.threads; ++t) th.emplace_back(scan_worker, t);
        for (auto& x : th) x.join();
    }
    if (verbose) fprintf(stderr, "[sf] pass1 seedhits=%llu ungapped=%llu sw=%llu\n",
                         (unsigned long long)STAT_SEEDHITS.load(),
                         (unsigned long long)STAT_UNG.load(),
                         (unsigned long long)STAT_SW.load());

    if (P.profile) {
        init_qcond();
        QLOG2C.assign(QS.name.size(), (float)LOG2_LAVG2);
        QLAMBDA.assign(QS.name.size(), (float)KA_LAMBDA);
        PROF_NEXT.store(0);
        std::vector<std::thread> th;
        for (int t = 0; t < P.threads; ++t) th.emplace_back(profile_worker);
        for (auto& x : th) x.join();
        if (verbose) fprintf(stderr, "[sf] profile pass: %llu queries, %llu rescored alignments\n",
                             (unsigned long long)STAT_PROFQ.load(),
                             (unsigned long long)STAT_PROFALN.load());
    }

    FILE* out = fopen(opath, "wb");
    if (!out) { fprintf(stderr, "cannot write %s\n", opath); return 2; }
    std::string buf;
    buf.reserve(1 << 22);
    char num[64];
    const char* fend = DB.data + DB.size;
    for (size_t i = 0; i < QS.name.size(); ++i) {
        std::vector<Hit>& h = TOP[i].h;
        std::sort(h.begin(), h.end(), [](const Hit& a, const Hit& b) { return a.bits > b.bits; });
        for (size_t k = 0; k < h.size(); ++k) {
            const char* p = DB.data + h[k].off + 1;
            const char* e = p;
            while (e < fend && *e != '\n' && *e != '\r' && *e != ' ' && *e != '\t') ++e;
            double l2c = P.profile ? (double)QLOG2C[i] : LOG2_LAVG2;
            double kk = LAVG * LAVG / pow(2.0, l2c);
            double ev = (P.scoremode == 1 || P.profile)
                ? DB_NSEQ * kk * pow(2.0, -((double)h[k].bits - l2c))
                : SEARCHSP[i] * pow(2.0, -(double)h[k].bits);
            if (ev > P.evalue) break;
            buf += QS.name[i];
            buf += '\t';
            buf.append(p, e - p);
            buf += '\t';
            snprintf(num, sizeof num, "%.3g\t%.1f\n", ev, (double)h[k].bits);
            buf += num;
        }
        if (buf.size() > (1u << 21)) { fwrite(buf.data(), 1, buf.size(), out); buf.clear(); }
    }
    if (!buf.empty()) fwrite(buf.data(), 1, buf.size(), out);
    fclose(out);
    return 0;
}
