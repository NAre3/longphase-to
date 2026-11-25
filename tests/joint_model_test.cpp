// 聯合似然模型 A 層測試入口（只給測試程式用；longphase-to 本體不連這個檔）。
// 讀原型中間表轉出的平面 TSV（由研究紀錄的 export 腳本產生），呼叫 JointModel.cpp 的同一組函式，寫出結果供比對。
//
//   comps <pts.tsv> <out.tsv> <p> <eps> <xmode mix|round> <qmode llr|half> [em2]
//   omega <pts.tsv> <out.tsv> <p> <eps>
//   full  <pts.tsv> <out.tsv> <p> <eps> <purpleFemale 0|1> <useOmega 0|1> <fasta|->
//   hmm   <dir> <out.tsv> <p> <eps_fixed|->     （dir：segments.tsv anchors.tsv phased.tsv reads.tsv points.tsv）
//   sex   <anchors.tsv> <fai> <out.tsv>
#include "JointModel.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include <htslib/faidx.h>

using namespace joint_model;

namespace {
struct Table {
    std::vector<std::string> header;
    std::map<std::string, size_t> col;
    std::vector<std::vector<std::string>> rows;
    const std::string &get(size_t r, const std::string &name) const {
        auto it = col.find(name);
        if(it == col.end()){ std::cerr << "missing column " << name << "\n"; exit(2); }
        return rows[r][it->second];
    }
    bool has(const std::string &name) const { return col.count(name) > 0; }
};
std::vector<std::string> split(const std::string &s){
    std::vector<std::string> out; std::string cur; std::istringstream ss(s);
    while(std::getline(ss, cur, '\t')){ out.push_back(cur); }
    if(!s.empty() && s.back() == '\t'){ out.push_back(""); }
    return out;
}
Table readTsv(const std::string &path){
    Table t; std::ifstream in(path); std::string line;
    if(!in){ std::cerr << "cannot open " << path << "\n"; exit(2); }
    std::getline(in, line); t.header = split(line);
    for(size_t i = 0; i < t.header.size(); ++i){ t.col[t.header[i]] = i; }
    while(std::getline(in, line)){ if(!line.empty()){ t.rows.push_back(split(line)); } }
    return t;
}
double num(const std::string &s){
    if(s.empty() || s == "nan" || s == "NaN" || s == "NA"){ return std::nan(""); }
    return std::strtod(s.c_str(), nullptr);
}
bool flag(const std::string &s){ return s == "True" || s == "true" || s == "1"; }

std::vector<PointInput> readPoints(const Table &t){
    std::vector<PointInput> v(t.rows.size());
    for(size_t r = 0; r < t.rows.size(); ++r){
        PointInput &p = v[r];
        p.chrom = t.get(r, "chrom"); p.pos1 = std::atoi(t.get(r, "pos").c_str());
        p.ref = t.get(r, "ref"); p.alt = t.get(r, "alt");
        p.c.h1r = std::atol(t.get(r, "h1r").c_str()); p.c.h1a = std::atol(t.get(r, "h1a").c_str());
        p.c.h2r = std::atol(t.get(r, "h2r").c_str()); p.c.h2a = std::atol(t.get(r, "h2a").c_str());
        p.c.unr = std::atol(t.get(r, "unr").c_str()); p.c.una = std::atol(t.get(r, "una").c_str());
        p.c.cfr = std::atol(t.get(r, "cfr").c_str()); p.c.cfa = std::atol(t.get(r, "cfa").c_str());
        p.err = num(t.get(r, "err"));
        p.Mj = num(t.get(r, "Mj")); p.Mn = num(t.get(r, "Mn"));
        if(t.has("seg_idx")){ p.segIdx = static_cast<int>(num(t.get(r, "seg_idx"))); }
        if(t.has("seg_unbal")){ p.segUnbal = flag(t.get(r, "seg_unbal")); }
        if(t.has("tPS")){ const double x = num(t.get(r, "tPS")); p.tps = std::isfinite(x) ? static_cast<long>(x) : -1; }
        if(t.has("cto_PASS")){ p.ctoPass = flag(t.get(r, "cto_PASS")); }
        if(t.has("gnomad_rm")){ p.frozen = flag(t.get(r, "gnomad_rm")); }
        if(t.has("xhemi")){ p.xhemi = flag(t.get(r, "xhemi")); }
        if(t.has("ci")){ p.ci = std::atoi(t.get(r, "ci").c_str()); }
    }
    return v;
}
std::vector<double> col(const Table &t, const std::string &name){
    std::vector<double> v(t.rows.size());
    for(size_t r = 0; r < t.rows.size(); ++r){ v[r] = num(t.get(r, name)); }
    return v;
}
void put(std::ostream &o, double v){
    char b[40]; std::snprintf(b, sizeof(b), "%.17g", v); o << b;
}

int modeComps(int argc, char **argv){
    if(argc < 8){ return 2; }
    Table t = readTsv(argv[2]);
    const double p = num(argv[4]), eps = num(argv[5]);
    const std::string xmode = argv[6], qmode = argv[7];
    const bool em2 = argc > 8 && std::string(argv[8]) == "em2";
    std::vector<PointInput> pts = readPoints(t);
    std::vector<double> llr = qmode == "half" ? std::vector<double>(pts.size(), 0.0) : col(t, "llr");
    std::vector<Row> L(pts.size());
    for(size_t i = 0; i < pts.size(); ++i){
        double a, b;
        double x = minorX(pts[i].Mj, pts[i].Mn, pts[i].segUnbal, a, b);
        if(xmode == "round"){ x = b; }
        const auto q = lqPair(llr[i]);
        L[i] = compsDiploid(pts[i], p, eps, a, x, q.first, q.second, nullptr);
    }
    std::vector<Row> post; std::vector<std::vector<double>> rho; std::vector<int> it, nl;
    if(em2){
        std::vector<int> bidx(pts.size());
        for(size_t i = 0; i < pts.size(); ++i){ bidx[i] = pts[i].ctoPass ? 0 : 1; }
        layerEm(L, bidx, post, rho, it, nl);
    }
    std::ofstream o(argv[3]);
    o << "L_S\tL_Ghet\tL_Ghom\tL_N" << (em2 ? "\tpost_S" : "") << "\n";
    for(size_t i = 0; i < pts.size(); ++i){
        for(int j = 0; j < kComp; ++j){ if(j){ o << '\t'; } put(o, L[i][j]); }
        if(em2){ o << '\t'; put(o, post[i][0]); }
        o << '\n';
    }
    return 0;
}

int modeOmega(int argc, char **argv){
    if(argc < 6){ return 2; }
    Table t = readTsv(argv[2]);
    std::vector<PointInput> pts = readPoints(t);
    std::vector<OmegaFitRow> rows;
    fitOmega(pts, col(t, "llr"), num(argv[4]), num(argv[5]), &rows);
    std::ofstream o(argv[3]);
    static const char *hcName[3] = {"bal", "maj", "min"};
    o << "cntype\tn\thap\tc\tm\tomega\n";
    for(const auto &r : rows){ o << r.cntype << '\t' << r.n << '\t' << hcName[r.hc] << '\t' << r.c << '\t' << r.m << '\t'; put(o, r.omega); o << '\n'; }
    return 0;
}

int modeFull(int argc, char **argv){
    if(argc < 9){ return 2; }
    Table t = readTsv(argv[2]);
    std::vector<PointInput> pts = readPoints(t);
    ModelConfig cfg;
    cfg.p = num(argv[4]); cfg.eps = num(argv[5]); cfg.purpleFemale = flag(argv[6]); cfg.useOmega = flag(argv[7]);
    const std::string fasta = argv[8];
    std::vector<int> ciFa(pts.size(), -2);
    if(fasta != "-"){
        faidx_t *fai = fai_load(fasta.c_str());
        std::map<std::string, std::string> seq;
        for(size_t i = 0; i < pts.size(); ++i){
            if(!seq.count(pts[i].chrom)){
                hts_pos_t len = 0;
                char *s = faidx_fetch_seq64(fai, pts[i].chrom.c_str(), 0, HTS_POS_MAX, &len);
                seq[pts[i].chrom] = s ? std::string(s, len) : std::string();
                free(s);
            }
            ciFa[i] = ctxIndex(seq[pts[i].chrom], pts[i].pos1, pts[i].ref, pts[i].alt);
        }
        fai_destroy(fai);
    }
    ModelOutput out;
    scorePool(pts, col(t, "llr"), cfg, out);
    std::ofstream o(argv[3]);
    o << "LM_S\tLM_Ghet\tLM_Ghom\tLM_N\tbidx\tpost_M\tlr_sig\tpost_sig\tsomatic\tci_fa\n";
    for(size_t i = 0; i < pts.size(); ++i){
        for(int j = 0; j < kComp; ++j){ put(o, out.LM[i][j]); o << '\t'; }
        o << out.bidx[i] << '\t'; put(o, out.postM[i]); o << '\t'; put(o, out.lrSig[i]); o << '\t';
        put(o, out.postSig[i]); o << '\t' << static_cast<int>(out.somatic[i]) << '\t' << ciFa[i] << '\n';
    }
    std::ofstream pi(std::string(argv[3]) + ".pi.tsv");
    pi << "arm\tstratum\tn\tpi_S\tpi_Ghet\tpi_Ghom\tpi_N\n";
    for(int j = 0; j < kStrata; ++j){
        if(out.rhoM[j].empty()){ continue; }
        for(int arm = 0; arm < 2; ++arm){
            const auto &r = arm == 0 ? out.rhoM[j] : out.rhoSig[j];
            pi << (arm == 0 ? "M" : "sig") << '\t' << kStratumName[j] << '\t' << out.nPerLayer[j];
            for(double v : r){ pi << '\t'; put(pi, v); }
            pi << '\n';
        }
    }
    std::ofstream om(std::string(argv[3]) + ".omega.tsv");
    om << "rule\t" << out.omegaRule << "\n";
    static const char *hcName[3] = {"bal", "maj", "min"};
    for(const auto &e : out.omega){
        om << e.first.a << "+" << e.first.x << '\t' << hcName[e.first.hc] << '\t' << e.first.c;
        for(double v : e.second){ om << '\t'; put(om, v); }
        om << '\n';
    }
    return 0;
}

int modeHmm(int argc, char **argv){
    if(argc < 6){ return 2; }
    const std::string dir = argv[2];
    const double p = num(argv[4]);
    Table sg = readTsv(dir + "/segments.tsv");
    std::vector<HmmSegment> segs;
    for(size_t r = 0; r < sg.rows.size(); ++r){
        const size_t idx = static_cast<size_t>(std::atol(sg.get(r, "seg_idx").c_str()));
        if(segs.size() <= idx){ segs.resize(idx + 1); }
        HmmSegment &s = segs[idx];
        s.chrom = sg.get(r, "chromosome"); s.start = std::atoi(sg.get(r, "start").c_str()); s.end = std::atoi(sg.get(r, "end").c_str());
        s.a = num(sg.get(r, "a")); s.x = num(sg.get(r, "x")); s.unbal = flag(sg.get(r, "unbal"));
    }
    Table an = readTsv(dir + "/anchors.tsv");
    std::map<std::string, std::vector<HmmAnchor>> anchors;
    for(size_t r = 0; r < an.rows.size(); ++r){ anchors[an.get(r, "chrom")].push_back({std::atoi(an.get(r, "pos").c_str()), std::atol(an.get(r, "PS").c_str())}); }
    Table ph = readTsv(dir + "/phased.tsv");
    PhasedCount phc;
    for(size_t r = 0; r < ph.rows.size(); ++r){ phc[{ph.get(r, "chrom"), std::atol(ph.get(r, "PS").c_str())}].push_back(std::atoi(ph.get(r, "pos").c_str())); }
    for(auto &e : phc){ std::sort(e.second.begin(), e.second.end()); }
    Table rd = readTsv(dir + "/reads.tsv");
    std::map<std::string, std::vector<HmmRead>> reads;
    for(size_t r = 0; r < rd.rows.size(); ++r){
        reads[rd.get(r, "chrom")].push_back({std::atoi(rd.get(r, "seg_idx").c_str()), std::atol(rd.get(r, "PS").c_str()),
            std::atoi(rd.get(r, "hap").c_str()), std::atol(rd.get(r, "rs").c_str()), std::atol(rd.get(r, "re").c_str())});
    }
    std::vector<std::string> chromOrder;
    for(int i = 1; i <= 22; ++i){ chromOrder.push_back("chr" + std::to_string(i)); }
    chromOrder.push_back("chrX");
    HmmStats st;
    HmmUnits U = buildUnits(chromOrder, segs, reads, anchors, phc, p, st);
    int iters = 0;
    const double epsSelf = emEps(U, iters);
    Table pt = readTsv(dir + "/points.tsv");
    std::vector<PointInput> pts(pt.rows.size());
    for(size_t r = 0; r < pt.rows.size(); ++r){
        pts[r].chrom = pt.get(r, "chrom"); pts[r].pos1 = std::atoi(pt.get(r, "pos").c_str());
        pts[r].segIdx = static_cast<int>(num(pt.get(r, "seg_idx"))); pts[r].segUnbal = flag(pt.get(r, "seg_unbal"));
        const double x = num(pt.get(r, "tPS")); pts[r].tps = std::isfinite(x) ? static_cast<long>(x) : -1;
    }
    const std::string ef = argv[5];
    std::vector<double> Lfix;
    if(ef != "-"){ Lfix = hmmQ(pts, U, phc, num(ef)); }
    std::vector<double> Lself = hmmQ(pts, U, phc, epsSelf);
    std::ofstream o(argv[3]);
    o << "llr_fixed\tllr_self\n";
    for(size_t i = 0; i < pts.size(); ++i){ put(o, Lfix.empty() ? std::nan("") : Lfix[i]); o << '\t'; put(o, Lself[i]); o << '\n'; }
    std::ofstream g(std::string(argv[3]) + ".gate.tsv");
    g << "eps_self\titers\treads\treads_no_anchor\tunits\tsteps\n";
    put(g, epsSelf); g << '\t' << iters << '\t' << st.reads << '\t' << st.readsNoAnchor << '\t' << st.units << '\t' << st.steps << '\n';
    return 0;
}

int modeSex(int argc, char **argv){
    if(argc < 5){ return 2; }
    Table an = readTsv(argv[2]);
    std::map<std::string, long> per; long nx = 0;
    for(size_t r = 0; r < an.rows.size(); ++r){
        const std::string &c = an.get(r, "chrom");
        per[c] += 1;
        if(nonParX(c, std::atoi(an.get(r, "pos").c_str()))){ ++nx; }
    }
    std::map<std::string, long> len;
    std::ifstream f(argv[3]); std::string line;
    while(std::getline(f, line)){ auto v = split(line); if(v.size() >= 2){ len[v[0]] = std::atol(v[1].c_str()); } }
    const double ratio = sexAnchorRatio(per, nx, len);
    std::ofstream o(argv[4]);
    o << "ratio\tsex\n"; put(o, ratio); o << '\t' << (ratio < kMaleRatioMax ? "MALE" : "FEMALE") << '\n';
    return 0;
}
}  // namespace

int main(int argc, char **argv){
    if(argc < 2){ std::cerr << "usage: see header\n"; return 2; }
    const std::string m = argv[1];
    int rc = 2;
    if(m == "comps"){ rc = modeComps(argc, argv); }
    else if(m == "omega"){ rc = modeOmega(argc, argv); }
    else if(m == "full"){ rc = modeFull(argc, argv); }
    else if(m == "hmm"){ rc = modeHmm(argc, argv); }
    else if(m == "sex"){ rc = modeSex(argc, argv); }
    if(rc == 2){ std::cerr << "bad arguments\n"; }
    return rc;
}
