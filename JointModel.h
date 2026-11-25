#ifndef JOINT_MODEL_H
#define JOINT_MODEL_H

// 聯合似然模型（混合版，研究紀錄 2026-11-22 explore_lp_drops_to_pass_tp E52 規格、E53 F0＝E50 sig）。
//
// 本檔只有模型本體：純函式，不讀 BAM／VCF，不碰 graph。資料蒐集在 JointModelInput.cpp，流程接在
// PhasingProcess.cpp（TDF <= 0.9 時取代 germline 後置過濾，並用模型的判定跑最後一次 phasing）。
//
// 成分（每點、all 通道＝hap＋U）：S／Ghet／Ghom／N。
//   - hap-CN 指派 (a,x)／(x,a)，權重 q／1−q（q 來自沿錨點 HMM，E38）；x 為不平衡段的小數 minor（E37）。
//   - Ghet 的 ALT 所在 hap 兩方向邊際化（E35）。
//   - S 的 multiplicity：整數 c 的權重可由 ω 表覆寫（E43 估、E47 規則）；小數 c 用 E37 混合。
//   - 男性 chrX 非 PAR：半合子似然（E41），只進 Xhemi 兩層。
//   - 三核苷酸突變譜：S 欄加 log θ_S − log θ_B（E50，LOCO，排除 gnomAD 凍結點）。
//   - FILTER 分層（CTO_PASS／CTO_nonPASS × 是否 Xhemi）各自 EM。
//   - 判定：post(S) > .5 且非 gnomAD 凍結。
// 不含（之後再處理）：artifact 成分 A、小數段套 ω、共現、投票當證據。
// 預留：成分數由 kComp 決定；加 A 時改 EM 與 LL 的欄數，介面不變。
//
// 數值照原型（numpy／scipy）逐式寫：binom.logpmf 的 gammaln 式、np.logaddexp、logsumexp、
// scipy.optimize.minimize_scalar(method='bounded') 的 Brent 原碼。

#include <array>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace joint_model {

constexpr int kComp = 4;  // S, Ghet, Ghom, N
enum Component { COMP_S = 0, COMP_GHET = 1, COMP_GHOM = 2, COMP_N = 3 };
// 分層（E47 BASE）
enum Stratum { CTO_PASS = 0, CTO_NONPASS = 1, XHEMI_CTO_PASS = 2, XHEMI_CTO_NONPASS = 3 };
constexpr int kStrata = 4;
extern const char *const kStratumName[kStrata];

using Row = std::array<double, kComp>;

// ---------------------------------------------------------------- 數值工具
double binomLogpmf(long k, long n, double p);
double logaddexp(double a, double b);                 // np.logaddexp
double logsumexp(const std::vector<double> &v);       // scipy.special.logsumexp（一維）
std::pair<double, double> lqPair(double llr);         // E37 lq_pair：(log q, log(1−q))
double wfun(double p, double c1, double c2);          // E37 wfun
double npRound(double x);                             // np.round（half-even）

// ---------------------------------------------------------------- 每點輸入
struct Counts { long h1r = 0, h1a = 0, h2r = 0, h2a = 0, unr = 0, una = 0, cfr = 0, cfa = 0; };

struct PointInput {
    std::string chrom;
    int pos1 = 0;
    std::string ref, alt;
    Counts c;
    double err = 0;        // 依段型（GermlineFilter 規則）
    double Mj = 0, Mn = 0; // PURPLE 段 CN（四位小數）；NaN＝不在段內
    int segIdx = -1;       // 段序號（不在段內 -1）
    bool segUnbal = false; // 段的 round(major) != round(minor)
    long tps = -1;         // 最近錨點的 PS（GermlineFilter countChromosome）
    bool ctoPass = false;  // ClairS-TO FILTER PASS（parser originType == SOMATIC）
    bool frozen = false;   // gnomAD 凍結：H／G 都不可判且 AC >= 2
    bool xhemi = false;    // 男性 chrX 非 PAR
    int ci = -1;           // 三核苷酸 96 類序號（-1＝取不到）
};

// E36 cn_ab、E37 minor_x
void cnAB(double Mj, double Mn, double &a, double &b);
double minorX(double Mj, double Mn, bool scope, double &a, double &b);

// ---------------------------------------------------------------- ω 表（E43 method_m＋E47 omega_table／make_W）
// key＝(a, x, hapClass, c)，hapClass：0 bal、1 maj、2 min
struct OmegaKey {
    int a, x, hc, c;
    bool operator<(const OmegaKey &o) const {
        if(a != o.a) return a < o.a;
        if(x != o.x) return x < o.x;
        if(hc != o.hc) return hc < o.hc;
        return c < o.c;
    }
};
using OmegaTable = std::map<OmegaKey, std::vector<double>>;
struct OmegaFitRow { std::string cntype; int n; int hc; int c; int m; double omega; };

// 選點（E43 select_clean＋method_m 的 a∈2..4）、逐 CN 型 EM，回傳全部列（除錯用）與 n>=200 的 ω 表
OmegaTable fitOmega(const std::vector<PointInput> &pts, const std::vector<double> &llr, double p,
                    double eps, std::vector<OmegaFitRow> *rows = nullptr);

// 某點某條 hap（拷貝數 cv）的 ω 覆寫列（長度 mmax，NaN＝不覆寫）
std::vector<double> omegaRow(const OmegaTable &tab, double a, double x, double cv);

// ---------------------------------------------------------------- 似然
// comps47(sub=False) 的 all 通道。q：logq/log1mq。tab＝nullptr 表示等權。
Row compsDiploid(const PointInput &pt, double p, double eps, double a, double x, double logq, double log1mq,
                 const OmegaTable *tab);
// E41 c_tumor、hemi_comps
double cTumor(double Mj, double Mn, double p, bool purpleFemale);
Row compsHemi(const PointInput &pt, double p, double eps, double cT);

// ---------------------------------------------------------------- EM
// E36 em（tol 1e-9、maxit 5000、初值等分）
std::vector<double> emPi(const std::vector<Row> &L, int &iters);
Row postRow(const Row &L, const std::vector<double> &pi);
// 每層各自 EM；回傳每點後驗，rho[layer]（未出現層為空）
void layerEm(const std::vector<Row> &L, const std::vector<int> &bidx, std::vector<Row> &post,
             std::vector<std::vector<double>> &rho, std::vector<int> &iters, std::vector<int> &nPerLayer);

// ---------------------------------------------------------------- 三核苷酸譜（E50）
int ctxIndex(const std::string &chromSeq, int pos1, const std::string &ref, const std::string &alt);
std::string ctxName(int ci);
std::vector<double> sigLogLR(const std::vector<PointInput> &pts, const std::vector<double> &postM);

// ---------------------------------------------------------------- 沿錨點 HMM（E38）
struct HmmSegment { std::string chrom; int start = 0, end = 0; double a = 1, x = 1; bool unbal = false; };
struct HmmRead { int segIdx; long ps; int hap; long rs, re; };
struct HmmAnchor { int pos1; long ps; };
// (chrom, PS) → 排序的 phased het 記錄位置（任何 FILTER、任何類型）
using PhasedCount = std::map<std::pair<std::string, long>, std::vector<int>>;

struct HmmUnit {
    std::string chrom;
    std::vector<int> spos;       // 步的 1-based 錨點位置
    std::vector<long> scnt;      // 步位置的 phased 累計數
    std::vector<double> d;       // 每步 LLR
    std::vector<long> rs, re;    // 歸屬 read
    std::vector<int> rh, rstep;
    double l1 = 0, l2 = 0;
};
using HmmUnits = std::vector<std::pair<std::pair<int, long>, HmmUnit>>;  // 依原型插入順序

struct HmmStats { long reads = 0, readsNoAnchor = 0, units = 0, steps = 0; };

// reads：依染色體分組（染色體順序＝chromOrder）；anchors：依染色體，位置排序
HmmUnits buildUnits(const std::vector<std::string> &chromOrder, const std::vector<HmmSegment> &segs,
                    const std::map<std::string, std::vector<HmmRead>> &reads,
                    const std::map<std::string, std::vector<HmmAnchor>> &anchors,
                    const PhasedCount &ph, double p, HmmStats &stats);
double emEps(const HmmUnits &units, int &iters, double eps0 = 5.5e-4, double tol = 1e-6, int maxit = 300);
// 每點的 leave-out log-odds（h1 帶 major）；範圍外或無單位＝0
std::vector<double> hmmQ(const std::vector<PointInput> &pts, const HmmUnits &units, const PhasedCount &ph, double eps);
long phasedCnt(const PhasedCount &ph, const std::string &chrom, long ps, int pos1);

// ---------------------------------------------------------------- 男性 chrX（E41）
// GRCh38 PAR（1-based 含端點）
bool nonParX(const std::string &chrom, int pos1);
// 錨點密度比：chrX 非 PAR 每 Mb ÷ chr1–22 每 Mb；比值 < kMaleRatioMax 判男性
constexpr double kMaleRatioMax = 0.10;
double sexAnchorRatio(const std::map<std::string, long> &anchorsPerChrom, long anchorsXNonPar,
                      const std::map<std::string, long> &chromLen);

// ---------------------------------------------------------------- 整體
// 名目 TDF 0.2 一律等權（E47 omega_for_run）的替代：PURPLE TDF < 此值時等權。
// 重現原型規則、待改成機制規則：值取名目 0.2 與 0.4 的中點，落在 36 組 PURPLE TDF 的間隙 (.264, .386) 內（E52 §2.7）。
constexpr double kOmegaEqualTdfMax = 0.3;

struct ModelConfig {
    double p = 0;              // PURPLE purity（四位小數）
    double eps = 0;            // 讀錯鹼基的 ε（錨點第三鹼基）
    bool purpleFemale = true;  // PURPLE（AMBER）gender
    bool useOmega = true;      // false＝等權（名目 0.2 規則：PURPLE TDF < 門檻）
};
struct ModelOutput {
    std::vector<double> llr;             // HMM q 的 log-odds
    std::vector<Row> LM;                 // M 似然
    std::vector<int> bidx;
    std::vector<double> postM, lrSig, postSig;
    std::vector<Row> postSigRow;
    std::vector<char> somatic;           // 最終判定
    std::vector<std::vector<double>> rhoM, rhoSig;
    std::vector<int> nPerLayer;
    OmegaTable omega;
    std::vector<OmegaFitRow> omegaRows;
    std::string omegaRule;
};
// llr 已算好（HMM 或測試注入）之後的部分：ω、M 似然、4 層 EM、譜、再 EM、判定
void scorePool(const std::vector<PointInput> &pts, const std::vector<double> &llr, const ModelConfig &cfg,
               ModelOutput &out, const OmegaTable *omegaOverride = nullptr);

}  // namespace joint_model

#endif
