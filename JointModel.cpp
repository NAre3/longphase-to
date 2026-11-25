#include "JointModel.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <set>

// 每段註明對應的原型函式（探索根目錄 explore_lp_drops_to_pass_tp 的 E3x–E50 scripts/）。

namespace joint_model {

const char *const kStratumName[kStrata] = {"CTO_PASS", "CTO_nonPASS", "Xhemi_CTO_PASS", "Xhemi_CTO_nonPASS"};

namespace {
const double kNaN = std::numeric_limits<double>::quiet_NaN();
const double kNegInf = -std::numeric_limits<double>::infinity();
const double kLn2 = std::log(2.0);

double clip(double x, double lo, double hi){ return std::min(std::max(x, lo), hi); }
double xlogy(double x, double y){ return x == 0 ? 0.0 : x * std::log(y); }
double xlog1py(double x, double y){ return x == 0 ? 0.0 : x * std::log1p(y); }

// common38.lae：純量 log(e^a + e^b)
double lae(double a, double b){
    if(a == kNegInf){ return b; }
    if(b == kNegInf){ return a; }
    return (a > b ? a : b) + std::log1p(std::exp(-std::fabs(a - b)));
}
// common38._l
double logOrNegInf(double v){ return v > 0 ? std::log(v) : kNegInf; }

// E36 score36.wlse：log Σ w L ／ Σ w（只取 valid）
double wlse(const std::vector<double> &ll, const std::vector<double> &logw, const std::vector<char> *valid){
    std::vector<double> num, den;
    num.reserve(ll.size()); den.reserve(ll.size());
    for(size_t i = 0; i < ll.size(); ++i){
        const bool ok = valid == nullptr || (*valid)[i];
        num.push_back(ok ? ll[i] + logw[i] : kNegInf);
        den.push_back(ok ? logw[i] : kNegInf);
    }
    const double d = logsumexp(den);
    if(!std::isfinite(d)){ return kNegInf; }
    return logsumexp(num) - d;
}

bool isClose(double a, double b){ return std::fabs(a - b) <= 1e-8 + 1e-5 * std::fabs(b); }  // np.isclose 預設
}  // namespace

// ---------------------------------------------------------------- 數值工具
double binomLogpmf(long k, long n, double p){
    if(k < 0 || k > n){ return kNegInf; }
    const double combiln = std::lgamma(n + 1.0) - (std::lgamma(k + 1.0) + std::lgamma(n - k + 1.0));
    return combiln + xlogy(static_cast<double>(k), p) + xlog1py(static_cast<double>(n - k), -p);
}
double logaddexp(double x, double y){
    if(x == y){ return x + kLn2; }
    const double tmp = x - y;
    if(tmp > 0){ return x + std::log1p(std::exp(-tmp)); }
    if(tmp <= 0){ return y + std::log1p(std::exp(tmp)); }
    return tmp;
}
double logsumexp(const std::vector<double> &v){
    if(v.empty()){ return kNegInf; }
    size_t im = 0;
    for(size_t i = 1; i < v.size(); ++i){ if(v[i] > v[im]){ im = i; } }
    const double amax = v[im];
    if(amax == kNegInf){ return kNegInf; }
    if(!std::isfinite(amax)){ return amax; }
    double s = 0;
    for(size_t i = 0; i < v.size(); ++i){ if(i != im){ s += std::exp(v[i] - amax); } }
    return std::log1p(s) + amax;
}
std::pair<double, double> lqPair(double llr){ return {-logaddexp(0.0, -llr), -logaddexp(0.0, llr)}; }
double wfun(double p, double c1, double c2){
    const double D = p * (c1 + c2) + 2 * (1 - p);
    return D > 0 ? (p * c1 + 1 - p) / D : .5;
}
double npRound(double x){ return std::nearbyint(x); }

void cnAB(double Mj, double Mn, double &a, double &b){
    if(!(std::isfinite(Mj) && std::isfinite(Mn))){ a = 1; b = 1; return; }
    a = std::max(npRound(std::max(Mj, Mn)), 0.0);
    b = std::max(npRound(std::min(Mj, Mn)), 0.0);
}
double minorX(double Mj, double Mn, bool scope, double &a, double &b){
    cnAB(Mj, Mn, a, b);
    const double raw = std::max(std::fmin(Mj, Mn), 0.0);   // np.fmin：一邊 NaN 取另一邊
    return (scope && std::isfinite(raw)) ? raw : b;
}

// ---------------------------------------------------------------- hap 狀態（E43 hap_states43）
namespace {
struct HapStates {
    double lpres; bool vpres;
    std::vector<double> mu, lom; std::vector<char> ok;
};
HapStates hapStates(double c, const std::vector<double> *W){
    HapStates h;
    const double b0 = std::floor(c), phi = c - b0;
    const bool fr = phi > 0;
    const double b1 = fr ? b0 + 1 : b0;
    const double pres = b0 >= 1 ? 1.0 : phi;
    h.lpres = std::log(pres);
    h.vpres = pres > 0;
    const int mmax = std::max(static_cast<int>(b1), 1);
    for(int m = 1; m <= mmax; ++m){
        double om = m <= b0 ? 1.0 : ((fr && m == b1) ? phi : 0.0);
        if(W != nullptr && m <= static_cast<int>(W->size())){
            const double ov = (*W)[m - 1];
            if(std::isfinite(ov) && !fr && m <= b0){ om = ov; }
        }
        const double mu = (1 - phi) * std::min(static_cast<double>(m), b0) + phi * m;
        h.mu.push_back(mu); h.lom.push_back(std::log(om)); h.ok.push_back(om > 0);
    }
    return h;
}
}  // namespace

std::vector<double> omegaRow(const OmegaTable &tab, double a, double x, double cv){
    int mmax = 0;
    for(const auto &e : tab){ mmax = std::max(mmax, e.first.c); }
    std::vector<double> out(mmax, kNaN);
    const double xi = npRound(x);
    const bool xint = isClose(x, xi);
    const bool cint = isClose(cv, npRound(cv)) && xint;
    if(!cint){ return out; }
    const int hc = a == xi ? 0 : (cv == a ? 1 : 2);
    for(const auto &e : tab){
        const OmegaKey &k = e.first;
        if(a == k.a && xi == k.x && hc == k.hc && cv == k.c){
            for(int i = 0; i < k.c; ++i){ out[i] = e.second[i]; }
        }
    }
    return out;
}

// ---------------------------------------------------------------- 似然（E47 comps47 sub=False，all 通道）
Row compsDiploid(const PointInput &pt, double p, double eps, double a, double x, double logq, double log1mq,
                 const OmegaTable *tab){
    const long k1 = pt.c.h1a, n1 = pt.c.h1r + pt.c.h1a, k2 = pt.c.h2a, n2 = pt.c.h2r + pt.c.h2a;
    const long kU = pt.c.una + pt.c.cfa, nU = pt.c.unr + pt.c.una + pt.c.cfr + pt.c.cfa;
    const double lo = eps, hi = 1 - eps, err = pt.err;
    auto terms = [&](double f1, double f2, double w1, double pi11, double pi21){
        f1 = clip(f1, lo, hi); f2 = clip(f2, lo, hi);
        const double r1 = pi11 * f1 + (1 - pi11) * f2, r2 = pi21 * f1 + (1 - pi21) * f2, rU = w1 * f1 + (1 - w1) * f2;
        return binomLogpmf(k1, n1, r1) + binomLogpmf(k2, n2, r2) + binomLogpmf(kU, nU, rU);
    };
    std::vector<double> ghet, gw, Sl, sw; std::vector<char> Sv;
    double fw1 = 0, fpi11 = 0, fpi21 = 0;
    for(int ai = 0; ai < 2; ++ai){
        const double c1 = ai == 0 ? a : x, c2 = ai == 0 ? x : a;
        const double lw = (ai == 0 ? logq : log1mq) - kLn2;
        const double w1 = wfun(p, c1, c2);
        const double pi11 = (1 - err) * w1 / ((1 - err) * w1 + err * (1 - w1));
        const double pi21 = err * w1 / (err * w1 + (1 - err) * (1 - w1));
        if(ai == 0){ fw1 = w1; fpi11 = pi11; fpi21 = pi21; }
        for(int v = 1; v <= 2; ++v){
            const double cv = v == 1 ? c1 : c2;
            ghet.push_back(v == 1 ? terms(hi, lo, w1, pi11, pi21) : terms(lo, hi, w1, pi11, pi21));
            gw.push_back(lw);
            std::vector<double> W;
            if(tab != nullptr && !tab->empty()){ W = omegaRow(*tab, a, x, cv); }
            const HapStates st = hapStates(cv, (tab != nullptr && !tab->empty()) ? &W : nullptr);
            std::vector<double> perM, lom; std::vector<char> valM;
            for(size_t m = 0; m < st.mu.size(); ++m){
                const double fv = st.ok[m] ? p * st.mu[m] / (p * cv + 1 - p) : .5;
                perM.push_back(v == 1 ? terms(fv, lo, w1, pi11, pi21) : terms(lo, fv, w1, pi11, pi21));
                lom.push_back(st.ok[m] ? st.lom[m] : 0.0);
                valM.push_back(st.ok[m]);
            }
            Sl.push_back(wlse(perM, lom, &valM));
            Sv.push_back(st.vpres);
            sw.push_back(lw + (st.vpres ? st.lpres : 0.0));
        }
    }
    Row out;
    out[COMP_S] = wlse(Sl, sw, &Sv);
    out[COMP_GHET] = wlse(ghet, gw, nullptr);
    out[COMP_GHOM] = terms(hi, hi, fw1, fpi11, fpi21);
    out[COMP_N] = terms(lo, lo, fw1, fpi11, fpi21);
    return out;
}

double cTumor(double Mj, double Mn, double p, bool purpleFemale){
    double tot = (std::isfinite(Mj) ? Mj : kNaN) + (std::isfinite(Mn) ? std::max(Mn, 0.0) : 0.0);
    if(purpleFemale){ tot = tot + (1 - p) / p; }
    return std::isfinite(tot) ? std::max(npRound(tot), 0.0) : 1.0;
}

Row compsHemi(const PointInput &pt, double p, double eps, double cT){
    const double lo = eps, hi = 1 - eps;
    const long kh = pt.c.h1a + pt.c.h2a, nh = pt.c.h1r + pt.c.h1a + pt.c.h2r + pt.c.h2a;
    const long kU = pt.c.una + pt.c.cfa, nU = pt.c.unr + pt.c.una + pt.c.cfr + pt.c.cfa;
    auto ll = [&](double r){ r = clip(r, lo, hi); return binomLogpmf(kh, nh, r) + binomLogpmf(kU, nU, r); };
    const double D = p * cT + (1 - p);
    std::vector<double> acc;
    for(int m = 1; m <= static_cast<int>(cT); ++m){ acc.push_back(ll(p * m / D)); }
    Row out;
    out[COMP_S] = acc.empty() ? kNegInf : logsumexp(acc) - std::log(static_cast<double>(acc.size()));
    out[COMP_GHET] = kNegInf;
    out[COMP_GHOM] = ll(hi);
    out[COMP_N] = ll(lo);
    return out;
}

// ---------------------------------------------------------------- EM（E36 em／post_all，E47 layer_em）
Row postRow(const Row &L, const std::vector<double> &pi){
    std::vector<double> lp(kComp);
    for(int j = 0; j < kComp; ++j){ lp[j] = L[j] + std::log(std::max(pi[j], 1e-300)); }
    const double s = logsumexp(lp);
    Row r;
    for(int j = 0; j < kComp; ++j){ r[j] = std::exp(lp[j] - s); }
    return r;
}
std::vector<double> emPi(const std::vector<Row> &L, int &iters){
    std::vector<double> pi(kComp, 1.0 / kComp);
    const int maxit = 5000;
    const double tol = 1e-9;
    int it = 0;
    for(it = 0; it < maxit; ++it){
        std::vector<double> acc(kComp, 0.0);
        for(const Row &l : L){
            const Row r = postRow(l, pi);
            for(int j = 0; j < kComp; ++j){ acc[j] += r[j]; }
        }
        double d = 0;
        for(int j = 0; j < kComp; ++j){ acc[j] /= static_cast<double>(L.size()); d = std::max(d, std::fabs(acc[j] - pi[j])); }
        pi = acc;
        if(d < tol){ break; }
    }
    iters = std::min(it + 1, maxit);
    return pi;
}
void layerEm(const std::vector<Row> &L, const std::vector<int> &bidx, std::vector<Row> &post,
             std::vector<std::vector<double>> &rho, std::vector<int> &iters, std::vector<int> &nPerLayer){
    post.assign(L.size(), Row{kNaN, kNaN, kNaN, kNaN});
    rho.assign(kStrata, std::vector<double>());
    iters.assign(kStrata, 0); nPerLayer.assign(kStrata, 0);
    for(int j = 0; j < kStrata; ++j){
        std::vector<Row> sub; std::vector<size_t> idx;
        for(size_t i = 0; i < L.size(); ++i){ if(bidx[i] == j){ sub.push_back(L[i]); idx.push_back(i); } }
        nPerLayer[j] = static_cast<int>(sub.size());
        if(sub.empty()){ continue; }
        rho[j] = emPi(sub, iters[j]);
        for(size_t t = 0; t < idx.size(); ++t){ post[idx[t]] = postRow(sub[t], rho[j]); }
    }
}

// ---------------------------------------------------------------- ω（E43 select_clean／mfit_states／em_bytype，E47 omega_table）
namespace {
bool isAutosomeName(const std::string &chrom){
    std::string c = chrom.rfind("chr", 0) == 0 ? chrom.substr(3) : chrom;
    if(c.empty() || c.size() > 2){ return false; }
    for(char ch : c){ if(!std::isdigit(static_cast<unsigned char>(ch))){ return false; } }
    const int v = std::stoi(c);
    return v >= 1 && v <= 22 && std::to_string(v) == c;
}
}  // namespace

OmegaTable fitOmega(const std::vector<PointInput> &pts, const std::vector<double> &llr, double p, double eps,
                    std::vector<OmegaFitRow> *rows){
    // select_clean（nmin 10）＋ a∈2..4
    struct T { size_t i; double a, x, q; };
    std::vector<T> sel;
    for(size_t i = 0; i < pts.size(); ++i){
        const PointInput &s = pts[i];
        const double Mj = s.Mj, Mn = s.Mn;
        const bool ok = std::isfinite(Mj) && std::isfinite(Mn);
        if(!ok){ continue; }
        const double hiV = std::fmax(Mj, Mn), loV = std::max(std::fmin(Mj, Mn), 0.0);
        const double mn0 = std::max(Mn, 0.0);
        const bool clean = std::fabs(Mj - npRound(Mj)) <= .2 && std::fabs(mn0 - npRound(mn0)) <= .2;
        const double a = npRound(hiV), x = npRound(loV);
        const long n12 = s.c.h1r + s.c.h1a + s.c.h2r + s.c.h2a;
        if(!(isAutosomeName(s.chrom) && !s.frozen && s.segIdx >= 0 && clean && a >= 1 && n12 >= 10)){ continue; }
        if(!(a >= 2 && a <= 4)){ continue; }
        // q38＝1/(1+exp(−clip(L,−700,700)))；平衡段 .5
        const double q38 = 1 / (1 + std::exp(-clip(llr[i], -700, 700)));
        sel.push_back({i, a, x, a != x ? q38 : .5});
    }
    OmegaTable tab;
    if(sel.empty()){ return tab; }
    int amax = 0;
    for(const T &t : sel){ amax = std::max(amax, static_cast<int>(t.a)); }
    // 欄名：S|hc|c|m（c=1..amax、m=1..c、hc=bal,maj,min）、Ssub、Ghet、Ghom、N
    struct Col { int kind; int hc, c, m; };   // kind 0 S、1 Ssub、2 Ghet、3 Ghom、4 N
    std::vector<Col> cols;
    for(int c = 1; c <= amax; ++c){ for(int m = 1; m <= c; ++m){ for(int hc = 0; hc < 3; ++hc){ cols.push_back({0, hc, c, m}); } } }
    cols.push_back({1, 0, 0, 0}); cols.push_back({2, 0, 0, 0}); cols.push_back({3, 0, 0, 0}); cols.push_back({4, 0, 0, 0});
    const size_t nc = cols.size();
    const size_t iSsub = nc - 4, iGhet = nc - 3, iGhom = nc - 2, iN = nc - 1;
    auto colIndexS = [&](int hc, int c, int m){ return static_cast<size_t>(((c - 1) * c / 2 + (m - 1)) * 3 + hc); };
    const double lo = eps, hi = 1 - eps;
    std::vector<std::vector<double>> L(sel.size(), std::vector<double>(nc, kNegInf));
    std::vector<std::string> types(sel.size());
    for(size_t r = 0; r < sel.size(); ++r){
        const T &t = sel[r];
        const PointInput &s = pts[t.i];
        const long k1 = s.c.h1a, n1 = s.c.h1r + s.c.h1a, k2 = s.c.h2a, n2 = s.c.h2r + s.c.h2a;
        const double err = s.err, a = t.a, x = t.x, q = t.q;
        types[r] = std::to_string(static_cast<int>(a)) + "+" + std::to_string(static_cast<int>(x));
        auto hapTerms = [&](double c1, double c2, double f1, double f2){
            const double w1 = wfun(p, c1, c2);
            const double pi11 = (1 - err) * w1 / ((1 - err) * w1 + err * (1 - w1));
            const double pi21 = err * w1 / (err * w1 + (1 - err) * (1 - w1));
            f1 = clip(f1, lo, hi); f2 = clip(f2, lo, hi);
            const double r1 = pi11 * f1 + (1 - pi11) * f2, r2 = pi21 * f1 + (1 - pi21) * f2;
            return binomLogpmf(k1, n1, r1) + binomLogpmf(k2, n2, r2);
        };
        std::vector<std::vector<double>> gl(nc), gw(nc);
        std::vector<std::vector<char>> gv(nc);
        const bool bal = a == x;
        for(int oi = 0; oi < 2; ++oi){
            const double c1 = oi == 0 ? a : x, c2 = oi == 0 ? x : a;
            const double lq = std::log(clip(oi == 0 ? q : 1 - q, 1e-300, 1));
            for(int v = 1; v <= 2; ++v){
                const double cv = v == 1 ? c1 : c2;
                const int hcl = bal ? 0 : (cv == a ? 1 : 2);
                const double lw = lq - kLn2;
                auto tt = [&](double f){ return hapTerms(c1, c2, v == 1 ? f : lo, v == 1 ? lo : f); };
                for(int c = 1; c <= amax; ++c){
                    for(int m = 1; m <= c; ++m){
                        const double f = p * m / (p * c + 1 - p);
                        const double ll = tt(f);
                        for(int hc = 0; hc < 3; ++hc){
                            const size_t ci = colIndexS(hc, c, m);
                            gl[ci].push_back(ll); gw[ci].push_back(lw); gv[ci].push_back(cv == c && hcl == hc);
                        }
                    }
                }
                for(double cc : {.5, .25}){
                    const double f = cc * p / std::max(p * cv + 1 - p, 1e-12);
                    gl[iSsub].push_back(tt(f)); gw[iSsub].push_back(lw + std::log(.5)); gv[iSsub].push_back(cv >= 1);
                }
                gl[iGhet].push_back(tt(hi)); gw[iGhet].push_back(lw); gv[iGhet].push_back(1);
            }
        }
        gl[iGhom] = {hapTerms(a, x, hi, hi)}; gw[iGhom] = {0.0}; gv[iGhom] = {1};
        gl[iN] = {hapTerms(a, x, lo, lo)}; gw[iN] = {0.0}; gv[iN] = {1};
        for(size_t ci = 0; ci < nc; ++ci){ L[r][ci] = wlse(gl[ci], gw[ci], &gv[ci]); }
    }
    // em_bytype（maxit 1000、tol 1e-8、初值＝有效欄等分）
    std::set<std::string> utypes(types.begin(), types.end());
    for(const std::string &ty : utypes){
        std::vector<size_t> m;
        for(size_t r = 0; r < sel.size(); ++r){ if(types[r] == ty){ m.push_back(r); } }
        std::vector<double> pi(nc, 0.0);
        double tot = 0;
        for(size_t ci = 0; ci < nc; ++ci){
            bool any = false;
            for(size_t r : m){ if(std::isfinite(L[r][ci])){ any = true; break; } }
            pi[ci] = any ? 1.0 : 0.0; tot += pi[ci];
        }
        for(double &v : pi){ v /= tot; }
        for(int it = 0; it < 1000; ++it){
            std::vector<double> acc(nc, 0.0), lp(nc);
            for(size_t r : m){
                for(size_t ci = 0; ci < nc; ++ci){ lp[ci] = L[r][ci] + std::log(std::max(pi[ci], 1e-300)); }
                const double ll = logsumexp(lp);
                for(size_t ci = 0; ci < nc; ++ci){ acc[ci] += std::exp(lp[ci] - ll); }
            }
            double d = 0;
            for(size_t ci = 0; ci < nc; ++ci){ acc[ci] /= static_cast<double>(m.size()); d = std::max(d, std::fabs(acc[ci] - pi[ci])); }
            pi = acc;
            if(d < 1e-8){ break; }
        }
        const int a = std::stoi(ty.substr(0, ty.find('+'))), x = std::stoi(ty.substr(ty.find('+') + 1));
        const int nt = static_cast<int>(m.size());
        std::vector<std::pair<int, int>> hcs;
        if(a == x){ hcs.push_back({0, a}); } else { hcs.push_back({1, a}); hcs.push_back({2, x}); }
        for(const auto &hcc : hcs){
            const int hc = hcc.first, c = hcc.second;
            if(c < 1){ continue; }
            std::vector<double> w;
            double s = 0;
            for(int mm = 1; mm <= c; ++mm){ w.push_back(pi[colIndexS(hc, c, mm)]); s += w.back(); }
            std::vector<double> om;
            for(int mm = 1; mm <= c; ++mm){
                om.push_back(s > 0 ? w[mm - 1] / s : kNaN);
                if(rows != nullptr){ rows->push_back({ty, nt, hc, c, mm, om.back()}); }
            }
            bool fin = true;
            for(double v : om){ if(!std::isfinite(v)){ fin = false; } }
            if(nt >= 200 && fin && c >= 2){ tab[{a, x, hc, c}] = om; }
        }
    }
    return tab;
}

// ---------------------------------------------------------------- 三核苷酸（E45 ctx96、E50 common50）
namespace {
char comp(char b){ switch(b){ case 'A': return 'T'; case 'C': return 'G'; case 'G': return 'C'; case 'T': return 'A'; default: return 'N'; } }
int baseIdx(char b){ switch(b){ case 'A': return 0; case 'C': return 1; case 'G': return 2; case 'T': return 3; default: return -1; } }
}  // namespace

int ctxIndex(const std::string &chromSeq, int pos1, const std::string &refIn, const std::string &altIn){
    if(refIn.size() != 1 || altIn.size() != 1){ return -1; }
    const long s = static_cast<long>(pos1) - 2;
    if(s < 0 || s + 3 > static_cast<long>(chromSeq.size())){ return -1; }
    std::string tri = chromSeq.substr(s, 3);
    for(char &c : tri){ c = static_cast<char>(std::toupper(static_cast<unsigned char>(c))); }
    char ref = static_cast<char>(std::toupper(static_cast<unsigned char>(refIn[0])));
    char alt = static_cast<char>(std::toupper(static_cast<unsigned char>(altIn[0])));
    if(tri[1] != ref){ return -1; }
    if(ref == 'G' || ref == 'A'){
        std::string rc(3, 'N');
        for(int i = 0; i < 3; ++i){ rc[i] = comp(tri[2 - i]); }
        tri = rc; ref = comp(ref); alt = comp(alt);
    }
    // CLASSES：r∈(C:AGT, T:ACG) × alt × 5' × 3'
    int ri, ai;
    if(ref == 'C'){ ri = 0; ai = alt == 'A' ? 0 : alt == 'G' ? 1 : alt == 'T' ? 2 : -1; }
    else if(ref == 'T'){ ri = 1; ai = alt == 'A' ? 0 : alt == 'C' ? 1 : alt == 'G' ? 2 : -1; }
    else { return -1; }
    const int li = baseIdx(tri[0]), rri = baseIdx(tri[2]);
    if(ai < 0 || li < 0 || rri < 0){ return -1; }
    return ((ri * 3 + ai) * 4 + li) * 4 + rri;
}
std::string ctxName(int ci){
    if(ci < 0){ return "NA"; }
    static const char *B = "ACGT";
    const int rri = ci % 4, li = (ci / 4) % 4, ai = (ci / 16) % 3, ri = ci / 48;
    const char r = ri == 0 ? 'C' : 'T';
    const char a = ri == 0 ? "AGT"[ai] : "ACG"[ai];
    return std::string(1, B[li]) + "[" + r + ">" + a + "]" + B[rri];
}

std::vector<double> sigLogLR(const std::vector<PointInput> &pts, const std::vector<double> &postM){
    std::map<std::string, std::array<double, 96>> perS, perB;
    std::array<double, 96> totS{}, totB{};
    for(size_t i = 0; i < pts.size(); ++i){
        const PointInput &s = pts[i];
        auto &ps = perS[s.chrom]; auto &pb = perB[s.chrom];
        (void)ps; (void)pb;
        if(s.ci < 0){ continue; }
        const double wS = s.frozen ? 0.0 : postM[i], wB = s.frozen ? 0.0 : 1 - postM[i];
        totS[s.ci] += wS; totB[s.ci] += wB;
        perS[s.chrom][s.ci] += wS; perB[s.chrom][s.ci] += wB;
    }
    std::map<std::string, std::array<double, 96>> lrByChrom;
    for(const auto &e : perS){
        std::array<double, 96> nS, nB, thB, thS;
        double sS = 0, sB = 0;
        for(int k = 0; k < 96; ++k){
            nS[k] = std::max(totS[k] - e.second[k], 0.0);
            nB[k] = std::max(totB[k] - perB[e.first][k], 0.0);
            sS += nS[k]; sB += nB[k];
        }
        for(int k = 0; k < 96; ++k){ thB[k] = (nB[k] + 1.0) / (sB + 96.0); }
        for(int k = 0; k < 96; ++k){ thS[k] = (nS[k] + 96.0 * thB[k]) / (sS + 96.0); }
        auto &lr = lrByChrom[e.first];
        for(int k = 0; k < 96; ++k){ lr[k] = std::log(thS[k]) - std::log(thB[k]); }
    }
    std::vector<double> out(pts.size(), 0.0);
    for(size_t i = 0; i < pts.size(); ++i){
        if(pts[i].ci >= 0){ out[i] = lrByChrom[pts[i].chrom][pts[i].ci]; }
    }
    return out;
}

// ---------------------------------------------------------------- HMM（E38 common38）
namespace {
double sk(long k, double eps){
    if(k <= 0){ return 0.0; }
    return 0.5 * (1.0 - std::pow(1.0 - 2.0 * eps, static_cast<double>(k)));
}
double Fp(double u, double ls, double l1s){
    if(ls == kNegInf){ return u; }
    return lae(u + l1s, ls) - lae(u + ls, l1s);
}
struct FB { std::vector<double> a, b, ls, l1s; };
FB fb(const HmmUnit &u, double eps){
    FB r;
    const size_t n = u.d.size();
    const size_t ng = n > 0 ? n - 1 : 0;
    r.ls.assign(ng, 0); r.l1s.assign(ng, 0);
    for(size_t i = 0; i + 1 < n; ++i){
        const double s = sk(u.scnt[i + 1] - u.scnt[i], eps);
        if(s > 0){ r.ls[i] = std::log(s); r.l1s[i] = std::log1p(-s); }
        else { r.ls[i] = kNegInf; r.l1s[i] = 0.0; }
    }
    r.a.assign(n, 0); r.b.assign(n, 0);
    double prev = 0;
    for(size_t i = 0; i < n; ++i){
        const double u0 = i == 0 ? u.d[i] : u.d[i] + Fp(prev, r.ls[i - 1], r.l1s[i - 1]);
        r.a[i] = u0; prev = u0;
    }
    if(n > 0){ r.b[n - 1] = 0.0; }
    for(long i = static_cast<long>(n) - 2; i >= 0; --i){ r.b[i] = Fp(r.b[i + 1] + u.d[i + 1], r.ls[i], r.l1s[i]); }
    return r;
}
std::vector<double> xiOf(const HmmUnit &u, const FB &f){
    const size_t n = u.d.size();
    std::vector<double> out(n > 0 ? n - 1 : 0);
    for(size_t i = 0; i + 1 < n; ++i){
        if(f.ls[i] == kNegInf){ out[i] = 0.0; continue; }
        const double uu = f.a[i], vv = u.d[i + 1] + f.b[i + 1];
        const double same = f.l1s[i] + lae(uu + vv, 0.0), diff = f.ls[i] + lae(uu, vv);
        out[i] = std::exp(diff - lae(same, diff));
    }
    return out;
}

// scipy.optimize._optimize._minimize_scalar_bounded（scipy 1.17 原碼逐行移植）
template <class F>
double boundedBrent(F func, double x1, double x2, double xatol, double &fval){
    const int maxfun = 500;
    const double sqrt_eps = std::sqrt(2.2e-16);
    const double golden_mean = 0.5 * (3.0 - std::sqrt(5.0));
    double a = x1, b = x2;
    double fulc = a + golden_mean * (b - a);
    double nfc = fulc, xf = fulc;
    double rat = 0.0, e = 0.0;
    double x = xf;
    double fx = func(x);
    int num = 1;
    double fu = std::numeric_limits<double>::infinity();
    double ffulc = fx, fnfc = fx;
    double xm = 0.5 * (a + b);
    double tol1 = sqrt_eps * std::fabs(xf) + xatol / 3.0;
    double tol2 = 2.0 * tol1;
    auto sign = [](double v){ return v > 0 ? 1.0 : (v < 0 ? -1.0 : 0.0); };
    while(std::fabs(xf - xm) > (tol2 - 0.5 * (b - a))){
        bool golden = true;
        if(std::fabs(e) > tol1){
            golden = false;
            double r = (xf - nfc) * (fx - ffulc);
            double q = (xf - fulc) * (fx - fnfc);
            double p = (xf - fulc) * q - (xf - nfc) * r;
            q = 2.0 * (q - r);
            if(q > 0.0){ p = -p; }
            q = std::fabs(q);
            r = e;
            e = rat;
            if((std::fabs(p) < std::fabs(0.5 * q * r)) && (p > q * (a - xf)) && (p < q * (b - xf))){
                rat = (p + 0.0) / q;
                x = xf + rat;
                if(((x - a) < tol2) || ((b - x) < tol2)){
                    const double si = sign(xm - xf) + ((xm - xf) == 0 ? 1.0 : 0.0);
                    rat = tol1 * si;
                }
            }
            else { golden = true; }
        }
        if(golden){
            e = xf >= xm ? a - xf : b - xf;
            rat = golden_mean * e;
        }
        const double si = sign(rat) + (rat == 0 ? 1.0 : 0.0);
        x = xf + si * std::max(std::fabs(rat), tol1);
        fu = func(x);
        num += 1;
        if(fu <= fx){
            if(x >= xf){ a = xf; } else { b = xf; }
            fulc = nfc; ffulc = fnfc;
            nfc = xf; fnfc = fx;
            xf = x; fx = fu;
        }
        else {
            if(x < xf){ a = x; } else { b = x; }
            if((fu <= fnfc) || (nfc == xf)){
                fulc = nfc; ffulc = fnfc;
                nfc = x; fnfc = fu;
            }
            else if((fu <= ffulc) || (fulc == xf) || (fulc == nfc)){
                fulc = x; ffulc = fu;
            }
        }
        xm = 0.5 * (a + b);
        tol1 = sqrt_eps * std::fabs(xf) + xatol / 3.0;
        tol2 = 2.0 * tol1;
        if(num >= maxfun){ break; }
    }
    fval = fx;
    return xf;
}

// common38.mstep
double mstep(const std::vector<long> &K, const std::vector<double> &XI){
    std::map<long, std::pair<double, long>> g;
    for(size_t i = 0; i < K.size(); ++i){ auto &e = g[K[i]]; e.first += XI[i]; e.second += 1; }
    std::vector<double> kk, sx, nn;
    for(const auto &e : g){ kk.push_back(static_cast<double>(e.first)); sx.push_back(e.second.first); nn.push_back(static_cast<double>(e.second.second)); }
    auto negq = [&](double le){
        const double e = std::exp(le);
        double tot = 0;
        for(size_t i = 0; i < kk.size(); ++i){
            double s = 0.5 * (1 - std::pow(1 - 2 * e, kk[i]));
            s = clip(s, 1e-300, 1 - 1e-16);
            tot += sx[i] * std::log(s) + (nn[i] - sx[i]) * std::log1p(-s);
        }
        return -tot;
    };
    double fval;
    const double x = boundedBrent(negq, std::log(1e-9), std::log(0.49), 1e-10, fval);
    return std::exp(x);
}

double pq(bool hasL, double aL, bool hasR, double vR, double s1, double s2){
    if(!hasL && !hasR){ return 0.0; }
    const double la[2] = {hasL ? aL : 0.0, 0.0};
    const double lb[2] = {hasR ? vR : 0.0, 0.0};
    const double T1[2][2] = {{logOrNegInf(1 - s1), logOrNegInf(s1)}, {logOrNegInf(s1), logOrNegInf(1 - s1)}};
    const double T2[2][2] = {{logOrNegInf(1 - s2), logOrNegInf(s2)}, {logOrNegInf(s2), logOrNegInf(1 - s2)}};
    double out[2];
    for(int zx = 0; zx < 2; ++zx){
        const double left = hasL ? lae(la[0] + T1[0][zx], la[1] + T1[1][zx]) : 0.0;
        const double right = hasR ? lae(T2[zx][0] + lb[0], T2[zx][1] + lb[1]) : 0.0;
        out[zx] = left + right;
    }
    return out[0] - out[1];
}

double pointQ(const HmmUnit &u, const FB &f, double eps, int pos1, long chCnt){
    const std::vector<double> &d = u.d;
    const long n = static_cast<long>(d.size());
    const long x0 = pos1 - 1;
    std::map<int, double> delta;
    for(size_t r = 0; r < u.rs.size(); ++r){
        if(u.rs[r] <= x0 && u.re[r] > x0){
            delta[u.rstep[r]] = delta[u.rstep[r]] + (u.rh[r] == 1 ? u.l1 : u.l2);
        }
    }
    const long t = std::upper_bound(u.spos.begin(), u.spos.end(), pos1) - u.spos.begin();
    const bool hasD = !delta.empty();
    const long dmin = hasD ? delta.begin()->first : 0, dmax = hasD ? delta.rbegin()->first : 0;
    auto dmod = [&](long i){ auto it = delta.find(static_cast<int>(i)); return d[i] - (it == delta.end() ? 0.0 : it->second); };
    double aL = 0, vR = 0;
    if(t >= 1){
        if(hasD && dmin <= t - 1){
            const long i0 = dmin;
            double cur = i0 == 0 ? dmod(i0) : dmod(i0) + Fp(f.a[i0 - 1], f.ls[i0 - 1], f.l1s[i0 - 1]);
            for(long i = i0 + 1; i < t; ++i){ cur = dmod(i) + Fp(cur, f.ls[i - 1], f.l1s[i - 1]); }
            aL = cur;
        }
        else { aL = f.a[t - 1]; }
    }
    if(t <= n - 1){
        if(hasD && dmax >= t){
            const long i1 = dmax;
            double cur = f.b[i1];
            for(long i = i1 - 1; i >= t; --i){ cur = Fp(cur + dmod(i + 1), f.ls[i], f.l1s[i]); }
            vR = dmod(t) + cur;
        }
        else { vR = d[t] + f.b[t]; }
    }
    const double s1 = t >= 1 ? sk(chCnt - u.scnt[t - 1], eps) : 0.0;
    const double s2 = t <= n - 1 ? sk(u.scnt[t] - chCnt, eps) : 0.0;
    return pq(t >= 1, aL, t <= n - 1, vR, s1, s2);
}
}  // namespace

long phasedCnt(const PhasedCount &ph, const std::string &chrom, long ps, int pos1){
    auto it = ph.find({chrom, ps});
    if(it == ph.end()){ return 0; }
    return std::upper_bound(it->second.begin(), it->second.end(), pos1) - it->second.begin();
}

HmmUnits buildUnits(const std::vector<std::string> &chromOrder, const std::vector<HmmSegment> &segs,
                    const std::map<std::string, std::vector<HmmRead>> &reads,
                    const std::map<std::string, std::vector<HmmAnchor>> &anchors,
                    const PhasedCount &ph, double p, HmmStats &stats){
    HmmUnits U;
    for(const std::string &ch : chromOrder){
        auto rit = reads.find(ch);
        if(rit == reads.end() || rit->second.empty()){ continue; }
        // groupby(['seg_idx','PS'])：key 排序、組內保持原順序
        std::map<std::pair<int, long>, std::vector<size_t>> groups;
        for(size_t i = 0; i < rit->second.size(); ++i){ groups[{rit->second[i].segIdx, rit->second[i].ps}].push_back(i); }
        auto ait = anchors.find(ch);
        static const std::vector<HmmAnchor> empty;
        const std::vector<HmmAnchor> &Ac = ait == anchors.end() ? empty : ait->second;
        for(const auto &g : groups){
            const int si = g.first.first; const long ps = g.first.second;
            const HmmSegment &s = segs[si];
            std::vector<long> apos1;
            for(const HmmAnchor &an : Ac){ if(an.ps == ps && an.pos1 >= s.start && an.pos1 <= s.end){ apos1.push_back(an.pos1); } }
            std::sort(apos1.begin(), apos1.end());
            std::vector<long> apos0(apos1.size());
            for(size_t i = 0; i < apos1.size(); ++i){ apos0[i] = apos1[i] - 1; }
            std::vector<long> rs, re; std::vector<int> rh; std::vector<long> ja;
            for(size_t idx : g.second){
                const HmmRead &r = rit->second[idx];
                ++stats.reads;
                const long ia = std::lower_bound(apos0.begin(), apos0.end(), r.rs) - apos0.begin();
                const long ib = std::lower_bound(apos0.begin(), apos0.end(), r.re) - apos0.begin();
                if(!(ib > ia)){ ++stats.readsNoAnchor; continue; }
                const long mid = (r.rs + r.re) / 2;
                const long j = std::lower_bound(apos0.begin(), apos0.end(), mid) - apos0.begin();
                const long jl = std::min(std::max(j - 1, ia), ib - 1), jr = std::min(std::max(j, ia), ib - 1);
                const long dl = std::labs(mid - apos0[jl]), dr = std::labs(apos0[jr] - mid);
                ja.push_back(dr < dl ? jr : jl);
                rs.push_back(r.rs); re.push_back(r.re); rh.push_back(r.hap);
            }
            std::vector<long> used(ja);
            std::sort(used.begin(), used.end());
            used.erase(std::unique(used.begin(), used.end()), used.end());
            std::vector<long> remap(apos0.size(), -1);
            for(size_t i = 0; i < used.size(); ++i){ remap[used[i]] = static_cast<long>(i); }
            HmmUnit u;
            u.chrom = ch;
            std::vector<long> n1(used.size(), 0), n2(used.size(), 0);
            for(size_t i = 0; i < ja.size(); ++i){
                const int st = static_cast<int>(remap[ja[i]]);
                u.rstep.push_back(st);
                if(rh[i] == 1){ ++n1[st]; } else if(rh[i] == 2){ ++n2[st]; }
            }
            const double a = s.a, x = s.x;
            const double wab = wfun(p, a, x), wba = wfun(p, x, a);
            u.l1 = std::log(wab / wba); u.l2 = std::log((1 - wab) / (1 - wba));
            for(size_t i = 0; i < used.size(); ++i){
                const int pos = static_cast<int>(apos1[used[i]]);
                u.spos.push_back(pos);
                u.scnt.push_back(phasedCnt(ph, ch, ps, pos));
                u.d.push_back(static_cast<double>(n1[i]) * u.l1 + static_cast<double>(n2[i]) * u.l2);
            }
            u.rs = rs; u.re = re; u.rh = rh;
            ++stats.units; stats.steps += static_cast<long>(used.size());
            U.push_back({{si, ps}, std::move(u)});
        }
    }
    return U;
}

double emEps(const HmmUnits &units, int &iters, double eps0, double tol, int maxit){
    double eps = eps0;
    int it = 0;
    for(it = 0; it < maxit; ++it){
        std::vector<long> KK; std::vector<double> XX;
        for(const auto &e : units){
            const HmmUnit &u = e.second;
            if(u.d.size() < 2){ continue; }
            const FB f = fb(u, eps);
            const std::vector<double> x = xiOf(u, f);
            for(size_t i = 0; i + 1 < u.d.size(); ++i){ KK.push_back(u.scnt[i + 1] - u.scnt[i]); XX.push_back(x[i]); }
        }
        if(KK.empty()){ break; }
        const double nw = mstep(KK, XX);
        if(std::fabs(nw - eps) <= tol * eps){ eps = nw; break; }
        eps = nw;
    }
    iters = std::min(it + 1, maxit);
    return eps;
}

std::vector<double> hmmQ(const std::vector<PointInput> &pts, const HmmUnits &units, const PhasedCount &ph, double eps){
    std::vector<double> L(pts.size(), 0.0);
    std::map<std::pair<int, long>, size_t> index;
    for(size_t i = 0; i < units.size(); ++i){ index[units[i].first] = i; }
    std::map<std::pair<int, long>, std::vector<size_t>> byKey;
    for(size_t i = 0; i < pts.size(); ++i){
        if(!pts[i].segUnbal){ continue; }
        byKey[{pts[i].segIdx, pts[i].tps}].push_back(i);
    }
    for(const auto &e : byKey){
        auto it = index.find(e.first);
        if(it == index.end()){ continue; }
        const HmmUnit &u = units[it->second].second;
        const FB f = fb(u, eps);
        for(size_t r : e.second){
            const long cc = phasedCnt(ph, u.chrom, e.first.second, pts[r].pos1);
            L[r] = pointQ(u, f, eps, pts[r].pos1, cc);
        }
    }
    return L;
}

// ---------------------------------------------------------------- 男性 chrX（E41 common41）
bool nonParX(const std::string &chrom, int pos1){
    if(chrom != "chrX"){ return false; }
    const bool inPar = (pos1 >= 10001 && pos1 <= 2781479) || (pos1 >= 155701383 && pos1 <= 156030895);
    return !inPar;
}
double sexAnchorRatio(const std::map<std::string, long> &anchorsPerChrom, long anchorsXNonPar,
                      const std::map<std::string, long> &chromLen){
    long nAuto = 0; double lAuto = 0;
    for(int i = 1; i <= 22; ++i){
        const std::string c = "chr" + std::to_string(i);
        auto it = anchorsPerChrom.find(c);
        if(it != anchorsPerChrom.end()){ nAuto += it->second; }
        auto lt = chromLen.find(c);
        if(lt != chromLen.end()){ lAuto += static_cast<double>(lt->second); }
    }
    auto lx = chromLen.find("chrX");
    if(lx == chromLen.end() || lAuto <= 0){ return kNaN; }
    const double Lx = static_cast<double>(lx->second) - (2781479 - 10001 + 1) - (156030895 - 155701383 + 1);
    const double da = nAuto / lAuto * 1e6, dx = anchorsXNonPar / Lx * 1e6;
    return da > 0 ? dx / da : kNaN;
}

// ---------------------------------------------------------------- 整體（E53 F0）
void scorePool(const std::vector<PointInput> &pts, const std::vector<double> &llr, const ModelConfig &cfg,
               ModelOutput &out, const OmegaTable *omegaOverride){
    const size_t n = pts.size();
    out.llr = llr;
    // ω：E43 method_m（arm PURPLE）→ E47 omega_for_run
    out.omega.clear(); out.omegaRows.clear();
    if(omegaOverride != nullptr){
        out.omega = *omegaOverride;
        out.omegaRule = out.omega.empty() ? "override_equal" : "override_table";
    }
    else {
        out.omega = fitOmega(pts, llr, cfg.p, cfg.eps, &out.omegaRows);
        if(!cfg.useOmega){
            out.omega.clear();
            out.omegaRule = "tdf_low_equal";
        }
        else {
            out.omegaRule = out.omega.empty() ? "no_type_n>=200_equal" : "omega_n>=200";
        }
    }
    const OmegaTable *tab = out.omega.empty() ? nullptr : &out.omega;
    out.LM.assign(n, Row{});
    out.bidx.assign(n, 0);
    for(size_t i = 0; i < n; ++i){
        const PointInput &s = pts[i];
        if(s.xhemi){
            out.LM[i] = compsHemi(s, cfg.p, cfg.eps, cTumor(s.Mj, s.Mn, cfg.p, cfg.purpleFemale));
            out.bidx[i] = s.ctoPass ? XHEMI_CTO_PASS : XHEMI_CTO_NONPASS;
        }
        else {
            double a, b;
            const double x = minorX(s.Mj, s.Mn, s.segUnbal, a, b);
            const auto q = lqPair(llr[i]);
            out.LM[i] = compsDiploid(s, cfg.p, cfg.eps, a, x, q.first, q.second, tab);
            out.bidx[i] = s.ctoPass ? CTO_PASS : CTO_NONPASS;
        }
    }
    std::vector<Row> PM;
    std::vector<int> it;
    layerEm(out.LM, out.bidx, PM, out.rhoM, it, out.nPerLayer);
    out.postM.assign(n, 0);
    for(size_t i = 0; i < n; ++i){ out.postM[i] = PM[i][COMP_S]; }
    out.lrSig = sigLogLR(pts, out.postM);
    std::vector<Row> Ls(out.LM);
    for(size_t i = 0; i < n; ++i){ Ls[i][COMP_S] += out.lrSig[i]; }
    layerEm(Ls, out.bidx, out.postSigRow, out.rhoSig, it, out.nPerLayer);
    out.postSig.assign(n, 0); out.somatic.assign(n, 0);
    for(size_t i = 0; i < n; ++i){
        out.postSig[i] = out.postSigRow[i][COMP_S];
        out.somatic[i] = out.postSig[i] > .5 && !pts[i].frozen;
    }
}

}  // namespace joint_model
