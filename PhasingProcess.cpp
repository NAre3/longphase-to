#include "PhasingProcess.h"
#include "PhasingGraph.h"
#include "ParsingBam.h"
#include "SomaticRefinementPolicy.h"
#include "GermlineFilter.h"
#include "JointModel.h"

#include <cstdio>
#include <memory>
#include <set>

#include "amber/AmberPipeline.h"
#include "amber/SharedScanSink.h"
#include "purple/PurplePipeline.h"
#include "purple/PurpleInputAdapter.h"
#include "cobalt/CobaltConstants.h"
#include "cobalt/CobaltPipeline.h"
#include "cobalt/ReadDepth.h"
#include "common/CpDump.h"
#include "common/HumanChromosome.h"

namespace {

std::string fmtG(double v){
    char b[40];
    std::snprintf(b, sizeof(b), "%.6g", v);
    return b;
}
std::string fmtR(double v){
    char b[40];
    std::snprintf(b, sizeof(b), "%.17g", v);
    return b;
}

// TDF <= 0.9 的聯合似然模型（見建構子內的說明）。回傳 VCF 註記（模型沒有跑時為 nullptr，輸出維持投票結果）。
std::unique_ptr<ModelAnnotationSet> runJointModel(const PhasingParameters &params, SnpParser &snpFile,
        const std::vector<std::string> &chrName, std::map<std::string, ChrInfo> &chrInfoMap,
        const germline_filter::Inputs &germlineInputs, const std::map<std::string, std::string> &chrString,
        bool purpleFemale, double purpleTdf){
    std::time_t begin = time(NULL);
    std::cerr << "joint model ..." << std::endl;
    // 投票後 phasing 的 export 副本（exportPhasingResult 只改寫傳入的 PosPhasingResult，不動 graph）
    ChrPhasingResult votePhased;
    std::vector<std::string> allChrom;
    for(const auto &entry : chrInfoMap){ allChrom.push_back(entry.first); votePhased[entry.first]; }
    #pragma omp parallel for schedule(dynamic) num_threads(params.numThreads)
    for(int i = 0; i < static_cast<int>(allChrom.size()); i++){
        ChrInfo &chrInfo = chrInfoMap.at(allChrom[i]);
        PosPhasingResult copy = chrInfo.posPhasingResult;
        if(chrInfo.vGraph != nullptr){ chrInfo.vGraph->exportPhasingResult(copy, chrInfo.LOHSegments); }
        votePhased.at(allChrom[i]) = std::move(copy);
    }
    germline_filter::ModelInputs mi;
    PhasingParameters paramsCopy = params;
    if(!germline_filter::collectModelInputs(paramsCopy, snpFile, votePhased, germlineInputs, chrString, mi)){
        std::cerr << "joint model: not run, somatic calls from the vote are kept\n";
        return nullptr;
    }
    ChrPhasingResult().swap(votePhased);

    // 沿錨點 HMM（E38）：ε Baum-Welch，再算每點的 leave-out q
    std::time_t hmmBegin = time(NULL);
    joint_model::HmmStats hs;
    joint_model::HmmUnits units = joint_model::buildUnits(mi.chromOrder, mi.segs, mi.reads, mi.anchors, mi.phased, mi.p, hs);
    std::map<std::string, std::vector<joint_model::HmmRead>>().swap(mi.reads);
    int hmmIters = 0;
    const double hmmEps = joint_model::emEps(units, hmmIters);
    const std::vector<double> llr = joint_model::hmmQ(mi.pts, units, mi.phased, hmmEps);
    std::cerr << "joint model: HMM units " << hs.units << ", steps " << hs.steps << ", reads " << hs.reads
              << " (without anchor " << hs.readsNoAnchor << "), switch eps " << hmmEps << " (" << hmmIters << " iterations, "
              << difftime(time(NULL), hmmBegin) << "s)\n";
    joint_model::HmmUnits().swap(units);

    // ω、M 似然、4 層 EM、突變譜、再 EM、判定
    joint_model::ModelConfig cfg;
    cfg.p = mi.p;
    cfg.eps = mi.eps;
    cfg.purpleFemale = purpleFemale;
    // 名目 TDF 0.2 的組一律等權（E47 規則）。原型依樣本名判定；這裡以 PURPLE TDF < kOmegaEqualTdfMax 重現（E52 §2.7 Q4(a)），
    // 待改成機制規則。
    cfg.useOmega = !(purpleTdf < joint_model::kOmegaEqualTdfMax);
    joint_model::ModelOutput mo;
    joint_model::scorePool(mi.pts, llr, cfg, mo);
    long nSomatic = 0, nVoteYes = 0, nAgree = 0;
    for(size_t i = 0; i < mi.pts.size(); ++i){
        nSomatic += mo.somatic[i];
        nVoteYes += mi.voteYes[i];
        nAgree += mo.somatic[i] && mi.voteYes[i];
    }
    std::cerr << "joint model: pool " << mi.pts.size() << ", somatic " << nSomatic << " (vote " << nVoteYes << ", both " << nAgree
              << "); omega " << mo.omegaRule << " (PURPLE TDF " << purpleTdf << ")";
    for(int j = 0; j < joint_model::kStrata; ++j){
        if(mo.rhoSig[j].empty()){ continue; }
        std::cerr << "; " << joint_model::kStratumName[j] << " n=" << mo.nPerLayer[j] << " pi_S=" << mo.rhoSig[j][0];
    }
    std::cerr << "\n";

    // 判定寫回 graph，重設 phasing 狀態後再 phasing 一次（同投票後那一次的重設）
    std::map<std::string, std::map<int, bool>> decision;
    for(const auto &c : chrName){ decision[c]; }
    for(size_t i = 0; i < mi.pts.size(); ++i){
        bool &d = decision[mi.pts[i].chrom][mi.pts[i].pos1 - 1];
        d = d || mo.somatic[i];
    }
    std::vector<JointModelApplySummary> summaries(chrName.size());
    #pragma omp parallel for schedule(dynamic) num_threads(params.numThreads)
    for(int chrIdx = 0; chrIdx < static_cast<int>(chrName.size()); chrIdx++){
        ChrInfo &chrInfo = chrInfoMap[chrName[chrIdx]];
        VairiantGraph *vGraph = chrInfo.vGraph;
        if(vGraph == nullptr){
            continue;
        }
        summaries[chrIdx] = vGraph->applyJointModel(decision.at(chrName[chrIdx]));
        chrInfo.posPhasingResult = PosPhasingResult();
        for(LOHSegment &segment : chrInfo.LOHSegments){
            segment.startHapPos = -1;
            segment.endHaplotype = HAPLOTYPE_UNDEFINED;
        }
        chrInfo.ploidyRatioMap.clear();
        vGraph->phasingProcess(chrInfo.posPhasingResult, chrInfo.LOHSegments, &chrInfo.ploidyRatioMap);
    }
    JointModelApplySummary tot;
    for(const auto &s : summaries){
        tot.somatic += s.somatic; tot.somaticNotInGraph += s.somaticNotInGraph;
        tot.voteSomaticDropped += s.voteSomaticDropped; tot.voteNonSomaticAdded += s.voteNonSomaticAdded;
    }
    // 不在 graph 的染色體（沒有 vGraph）上判 S 的點也算「無法輸出」
    for(const auto &c : chrName){
        if(chrInfoMap[c].vGraph != nullptr){ continue; }
        for(const auto &e : decision[c]){ if(e.second){ ++tot.somaticNotInGraph; } }
    }
    std::cerr << "joint model: SNV nodes set somatic " << tot.somatic << " (vote SOMATIC dropped " << tot.voteSomaticDropped
              << ", added " << tot.voteNonSomaticAdded << "); model-somatic sites not in the graph " << tot.somaticNotInGraph
              << "; phasing again (" << difftime(time(NULL), begin) << "s)\n";

    // VCF 註記
    std::unique_ptr<ModelAnnotationSet> ann(new ModelAnnotationSet());
    ann->headerLines = {
        "##INFO=<ID=LPTO_POST_S,Number=1,Type=Float,Description=\"Joint model posterior of somatic (S) for SNVs in the candidate pool (TDF <= 0.9); PASS requires > 0.5 and not LPTO_FROZEN\">",
        "##INFO=<ID=LPTO_Q,Number=1,Type=Float,Description=\"Joint model posterior that haplotype 1 carries the major copy number (anchor HMM; 0.5 outside unbalanced PURPLE segments)\">",
        "##INFO=<ID=LPTO_SIG_LR,Number=1,Type=Float,Description=\"Trinucleotide-spectrum log likelihood ratio added to S (leave-one-chromosome-out)\">",
        "##INFO=<ID=LPTO_STRATUM,Number=1,Type=String,Description=\"Joint model EM stratum: CTO_PASS, CTO_nonPASS, Xhemi_CTO_PASS, Xhemi_CTO_nonPASS\">",
        "##INFO=<ID=LPTO_FROZEN,Number=0,Type=Flag,Description=\"gnomAD freeze: neither the same-haplotype ALT fraction nor the PURPLE-expected AF is decidable and gnomAD AC>=2\">",
        std::string("##LPTO_jointModel=<sex=") + (mi.male ? "MALE" : "FEMALE") + ",sexAnchorRatio=" + fmtG(mi.sexRatio)
            + ",purpleGender=" + (purpleFemale ? "FEMALE" : "MALE") + ",omega=" + mo.omegaRule + ",purity=" + fmtG(mi.p)
            + ",tdf=" + fmtG(purpleTdf) + ",eps=" + fmtG(mi.eps) + ",switchEps=" + fmtG(hmmEps) + ">"
    };
    for(size_t i = 0; i < mi.pts.size(); ++i){
        const joint_model::PointInput &pt = mi.pts[i];
        std::string info = "LPTO_POST_S=" + fmtG(mo.postSig[i]) + ";LPTO_Q=" + fmtG(1 / (1 + std::exp(-llr[i])))
            + ";LPTO_SIG_LR=" + fmtG(mo.lrSig[i]) + ";LPTO_STRATUM=" + joint_model::kStratumName[mo.bidx[i]];
        if(pt.frozen){ info += ";LPTO_FROZEN"; }
        ann->sites[pt.chrom][pt.pos1 - 1].push_back({{pt.ref, pt.alt}, info});
    }

    // 逐段 dump（--germline-filter-dump）：pool 每點與全組參數，供和原型比對
    if(!params.germlineFilterDump.empty()){
        std::ofstream d(params.germlineFilterDump);
        d << "chrom\tpos\tref\talt\th1r\th1a\th2r\th2a\tunr\tuna\tcfr\tcfa\ttPS\tMj\tMn\tseg_idx\tseg_unbal\terr\tcto_PASS\tvote_PASS"
             "\tHG_path\tAC\tgnomad_rm\txhemi\tci\tctx\tllr\tLM_S\tLM_Ghet\tLM_Ghom\tLM_N\tbidx\tpost_M\tlr_sig\tpost_sig\tsomatic\n";
        static const char *hg[3] = {"H", "G", "none"};
        for(size_t i = 0; i < mi.pts.size(); ++i){
            const joint_model::PointInput &pt = mi.pts[i];
            d << pt.chrom << '\t' << pt.pos1 << '\t' << pt.ref << '\t' << pt.alt << '\t' << pt.c.h1r << '\t' << pt.c.h1a << '\t'
              << pt.c.h2r << '\t' << pt.c.h2a << '\t' << pt.c.unr << '\t' << pt.c.una << '\t' << pt.c.cfr << '\t' << pt.c.cfa << '\t'
              << pt.tps << '\t' << fmtR(pt.Mj) << '\t' << fmtR(pt.Mn) << '\t' << pt.segIdx << '\t' << pt.segUnbal << '\t' << fmtR(pt.err) << '\t'
              << pt.ctoPass << '\t' << static_cast<int>(mi.voteYes[i]) << '\t' << hg[mi.hgPath[i]] << '\t' << mi.ac[i] << '\t' << pt.frozen << '\t'
              << pt.xhemi << '\t' << pt.ci << '\t' << joint_model::ctxName(pt.ci) << '\t' << fmtR(llr[i]);
            for(int j = 0; j < joint_model::kComp; ++j){ d << '\t' << fmtR(mo.LM[i][j]); }
            d << '\t' << mo.bidx[i] << '\t' << fmtR(mo.postM[i]) << '\t' << fmtR(mo.lrSig[i]) << '\t' << fmtR(mo.postSig[i])
              << '\t' << static_cast<int>(mo.somatic[i]) << '\n';
        }
        std::ofstream m(params.germlineFilterDump + ".model.tsv");
        m << "key\tvalue\n";
        m << "purity\t" << fmtR(mi.p) << "\neps\t" << fmtR(mi.eps) << "\ntdf\t" << fmtR(purpleTdf) << "\nsex\t" << (mi.male ? "MALE" : "FEMALE")
          << "\nsex_anchor_ratio\t" << fmtR(mi.sexRatio) << "\npurple_gender\t" << (purpleFemale ? "FEMALE" : "MALE")
          << "\nswitch_eps\t" << fmtR(hmmEps) << "\nswitch_eps_iters\t" << hmmIters << "\nhmm_units\t" << hs.units << "\nhmm_steps\t" << hs.steps
          << "\nhmm_reads\t" << hs.reads << "\nhmm_reads_no_anchor\t" << hs.readsNoAnchor << "\nomega_rule\t" << mo.omegaRule
          << "\npool\t" << mi.pts.size() << "\nsomatic\t" << nSomatic << "\nvote_pass_in_pool\t" << nVoteYes
          << "\nnodes_somatic\t" << tot.somatic << "\nsomatic_not_in_graph\t" << tot.somaticNotInGraph
          << "\nvote_somatic_dropped\t" << tot.voteSomaticDropped << "\nvote_nonsomatic_added\t" << tot.voteNonSomaticAdded << "\n";
        for(int j = 0; j < joint_model::kStrata; ++j){
            if(mo.rhoM[j].empty()){ continue; }
            for(int arm = 0; arm < 2; ++arm){
                const auto &r = arm == 0 ? mo.rhoM[j] : mo.rhoSig[j];
                m << "pi_" << (arm == 0 ? "M" : "sig") << "_" << joint_model::kStratumName[j] << "\t" << mo.nPerLayer[j];
                for(double v : r){ m << ',' << fmtR(v); }
                m << '\n';
            }
        }
        std::ofstream o(params.germlineFilterDump + ".omega.tsv");
        static const char *hcName[3] = {"bal", "maj", "min"};
        o << "cntype\tn\thap\tc\tm\tomega\tin_table\n";
        for(const auto &r : mo.omegaRows){
            o << r.cntype << '\t' << r.n << '\t' << hcName[r.hc] << '\t' << r.c << '\t' << r.m << '\t' << fmtR(r.omega) << '\t'
              << (mo.omega.count({std::stoi(r.cntype.substr(0, r.cntype.find('+'))), std::stoi(r.cntype.substr(r.cntype.find('+') + 1)), r.hc, r.c}) ? 1 : 0) << '\n';
        }
    }
    std::cerr << "joint model total: " << difftime(time(NULL), begin) << "s\n";
    return ann;
}

}  // namespace

PhasingProcess::PhasingProcess(PhasingParameters params)
{
    std::cerr<< "LongPhase-TO Ver " << params.version << "\n";
    std::cerr<< "\n";
    std::cerr<< "--- File Parameter --- \n";
    std::cerr<< "SNP File       : " << params.snpFile       << "\n";
    std::cerr<< "SV  File       : " << params.svFile        << "\n";
    std::cerr<< "MOD File       : " << params.modFile       << "\n";
    std::cerr<< "PON File       : " << params.ponFile       << "\n";
    std::cerr<< "Strict PON File: " << params.strictPonFile << "\n";
    std::cerr<< "REF File       : " << params.fastaFile     << "\n";
    std::cerr<< "Output Prefix  : " << params.resultPrefix  << "\n";
    std::cerr<< "Generate Dot   : " << ( params.generateDot ? "True" : "False" ) << "\n";
    std::cerr<< "Output LOH     : " << ( params.outputLOH ? "True" : "False" ) << "\n";
    std::cerr<< "Output SGE     : " << ( params.outputSGE ? "True" : "False" ) << "\n";
    std::cerr<< "Output LGE     : " << ( params.outputLGE ? "True" : "False" ) << "\n";
    std::cerr<< "Output GE      : " << ( params.outputGE ? "True" : "False" ) << "\n";
    std::cerr<< "BAM File       : ";
    for( auto file : params.bamFile){
        std::cerr<< file <<" " ;
    }
    std::cerr << "\n";

    std::cerr<< "\n";
    std::cerr<< "--- Phasing Parameter --- \n";
    std::cerr<< "Caller             : " << params.callerStr << "\n";
    std::cerr<< "Phase Indel        : " << ( params.phaseIndel ? "True" : "False" )  << "\n";
    std::cerr<< "Distance Threshold : " << params.distance        << "\n";
    std::cerr<< "Connect Adjacent   : " << params.connectAdjacent << "\n";
    std::cerr<< "Somatic Connect Adjacent   : " << params.somaticConnectAdjacent << "\n";
    std::cerr<< "Edge Threshold     : " << params.edgeThreshold   << "\n";
    std::cerr<< "Overlap Threshold  : " << params.overlapThreshold   << "\n";
    std::cerr<< "Mapping Quality    : " << params.mappingQuality  << "\n";
    std::cerr<< "Mismatch Rate      : " << params.mismatchRate  << "\n";
    std::cerr<< "Variant Confidence : " << params.snpConfidence   << "\n";
    std::cerr<< "ReadTag Confidence : " << params.readConfidence  << "\n";
    std::cerr<< "\n";

    std::cerr<< "--- Methylation XGBoost Parameter --- \n";
    std::cerr<< "Methyl XGBoost    : " << ( params.enableMethylXgb ? "True" : "False" ) << "\n";
    if(params.enableMethylXgb){
        std::cerr<< "Model Source      : embedded C++\n";
        std::cerr<< "SNV/indel Cutoff : " << params.methylXgbSnvThreshold
                 << "/" << params.methylXgbIndelThreshold << "\n";
        std::cerr<< "Purity Eligibility: <= " << somatic_refinement::kMethylXgbMaxPurity << "\n";
        std::cerr<< "Methyl Window     : " << params.methylXgbWindow << "\n";
        std::cerr<< "Meth High/Low     : " << params.methylXgbMethHigh << "/" << params.methylXgbMethLow << "\n";
    }
    std::cerr<< "\n";

    std::time_t processBegin = time(NULL);

    // load SNP vcf file
    std::time_t begin = time(NULL);
    std::cerr<< "parsing VCF ... ";
    SnpParser snpFile(params);
    std::cerr<< difftime(time(NULL), begin) << "s\n";

    // load PON vcf and strict PON vcf file
    begin = time(NULL);
    std::cerr<< "parsing PON VCF ... ";
    snpFile.setGermline(params.ponFile, params.strictPonFile);
    std::cerr<< difftime(time(NULL), begin) << "s\n";

    // load SV vcf file
    begin = time(NULL);
    std::cerr<< "parsing SV VCF ... ";
    SVParser svFile(params, snpFile);
    std::cerr<< difftime(time(NULL), begin) << "s\n";

    //Parse mod vcf file
	begin = time(NULL);
	std::cerr<< "parsing Meth VCF ... ";
    METHParser modFile(params, snpFile, svFile);
	std::cerr<< difftime(time(NULL), begin) << "s\n";

    // parsing ref fasta
    begin = time(NULL);
    std::cerr<< "reading reference ... ";
    std::vector<int> last_pos;
    for(auto chr :snpFile.getChrVec()){
        last_pos.push_back(snpFile.getLastSNP(chr));
    }
    FastaParser fastaParser(params.fastaFile, snpFile.getChrVec(), last_pos, params.numThreads);
    std::cerr<< difftime(time(NULL), begin) << "s\n";

    // get all detected chromosome
    std::vector<std::string> chrName = snpFile.getChrVec();

    // record chromosome info
    std::map<std::string, ChrInfo> chrInfoMap;
    // Initialize chrInfoMap entries for each chromosome name in advance
    // to avoid potential issues during parallel processing later
    for (std::vector<std::string>::iterator chrIter = chrName.begin(); chrIter != chrName.end(); chrIter++)    {
        chrInfoMap[*chrIter] = ChrInfo();
    }

    // init data structure and get core n
    htsThreadPool threadPool = {NULL, 0};

    // creat thread pool
    if (!(threadPool.pool = hts_tpool_init(params.numThreads))) {
        fprintf(stderr, "Error creating thread pool\n");
    }
    if (!params.disableCalling){
        std::cerr << "parsing BAM, somatic calling, and phasing" << std::endl;
    }else{
        std::cerr << "parsing BAM, and phasing" << std::endl;
    }
    begin = time(NULL);

    // ---- AMBER prescan ----
    //
    // CP-A1 → CP-A2b 全部在共用走訪之前完成，產出 evidence 與 RegionTask。
    // 之後每條染色體各自建一個 ContigSink，由共用走訪把 read 路由進去。
    amber::PipelineConfig amberCfg;
    amber::PrescanResult amberPrescan;
    // postscan 的結果要活過下面的 if 區塊：PURPLE 直接吃它，不經過檔案。
    amber::PostscanResult amberResult;
    std::vector<amber::ContigSink *> amberSinks(chrName.size(), nullptr);
    std::vector<std::string> scanContigs = chrName;

    if(params.amberEnabled()){
        amberCfg.lociPath = params.amberLoci;
        amberCfg.bedPath = params.amberExcludedBed;
        amberCfg.tumorBam = params.bamFile.front();
        amberCfg.outputDir = params.amberOutputDir;
        // PURPLE 啟用時中間檔案預設不落地——PURPLE 改吃記憶體結果，
        // 使用者要檔案就明確給 output dir。PURPLE 未啟用時維持既有行為。
        amberCfg.writeStageOutputs = !params.amberOutputDir.empty() || !params.purpleEnabled();
        amberCfg.sampleId = params.amberSampleId;
        amberCfg.minBaseQuality = params.amberMinBaseQuality;
        amberCfg.minMappingQuality = params.amberMinMapQuality;
        amberCfg.threads = params.numThreads;

        lp::CpDump::setDir(params.amberCpDumpDir);

        begin = time(NULL);
        std::cerr<< "AMBER prescan ... ";
        amberPrescan = amber::prescan(amberCfg);
        std::cerr<< difftime(time(NULL), begin) << "s\n";

        // 掃描的 contig 清單 = 候選 VCF 的 contig ∪ AMBER 的 contig。
        // 候選 VCF 沒有的 contig 仍必須被掃描，否則該 contig 上的 AMBER 位點整條缺席。
        const std::vector<std::pair<std::string, std::pair<std::size_t, std::size_t>>> taskIndex =
                amber::indexTasksByChromosome(amberPrescan.tasks);

        std::set<std::string> vcfContigs(chrName.begin(), chrName.end());
        for(const auto &entry : taskIndex){
            if(vcfContigs.find(entry.first) == vcfContigs.end()){
                scanContigs.push_back(entry.first);
            }
        }

        // sink 的擁有權放在這個 vector，索引與 scanContigs 對齊。
        // 先一次配置完，迴圈內不再有任何容器改動 → 平行迴圈無共享寫入。
        amberSinks.assign(scanContigs.size(), nullptr);
        for(const auto &entry : taskIndex){
            const std::size_t slot = std::find(scanContigs.begin(), scanContigs.end(), entry.first)
                    - scanContigs.begin();
            if(slot >= scanContigs.size()){
                continue;
            }
            amberSinks[slot] = new amber::ContigSink(
                    amberPrescan.tasks.data() + entry.second.first,
                    amberPrescan.tasks.data() + entry.second.second,
                    amberCfg.minMappingQuality, amberCfg.minBaseQuality);
        }
    }

    // ---- COBALT prescan ----
    //
    // CP-C1 → CP-C5 在共用走訪之前完成。與 AMBER 不同的是 COBALT 只需要**一個**
    // 全域 accumulator：ReadDepthAccumulator 內部依染色體分槽、各槽自己的 atomic
    // 陣列，故不同執行緒寫不同染色體的槽互不干擾。
    cobalt::PipelineConfig cobaltCfg;
    cobalt::PrescanResult cobaltPrescan;
    cobalt::PostscanResult cobaltResult;
    std::unique_ptr<cobalt::ReadDepthAccumulator> cobaltAccumulator;
    std::vector<cobalt::DepthSink *> cobaltSinks;
    std::map<std::string, int> cobaltContigLength;

    if(params.cobaltEnabled()){
        cobaltCfg.bamPath = params.bamFile.front();
        cobaltCfg.gcProfile = params.cobaltGcProfile;
        cobaltCfg.diploidBed = params.cobaltDiploidBed;
        cobaltCfg.excludedPath = params.cobaltExcludedRegions;
        cobaltCfg.outputDir = params.cobaltOutputDir.empty() ? "." : params.cobaltOutputDir;
        // 同上。COBALT 的 outputDir 預設為 "."（會寫進工作目錄），
        // 因此這裡必須靠 writeStageOutputs 才關得掉。
        cobaltCfg.writeStageOutputs = !params.cobaltOutputDir.empty() || !params.purpleEnabled();
        cobaltCfg.sampleId = params.cobaltSampleId.empty() ? "tumor" : params.cobaltSampleId;
        cobaltCfg.minMappingQuality = params.cobaltMinMapQuality;
        cobaltCfg.threads = params.numThreads;

        if(!params.amberEnabled()){
            lp::CpDump::setDir(params.amberCpDumpDir);
        }

        begin = time(NULL);
        std::cerr<< "COBALT prescan ... ";
        cobaltPrescan = cobalt::prescan(cobaltCfg);
        std::cerr<< difftime(time(NULL), begin) << "s\n";

        // COBALT 的 contig 來自 BAM header @SQ 過濾 isHumanChromosome（CobaltApplication.cpp:38-59），
        // 與候選 VCF、AMBER 的清單都可能不同 ⇒ 併進 scanContigs。
        std::set<std::string> known(scanContigs.begin(), scanContigs.end());
        for(const cobalt::ChromosomeSpec &c : cobaltPrescan.chromosomes){
            cobaltContigLength[c.name] = c.length;
            if(known.insert(c.name).second){
                scanContigs.push_back(c.name);
            }
        }

        cobaltAccumulator.reset(new cobalt::ReadDepthAccumulator(cobalt::WINDOW_SIZE));
        for(const cobalt::ChromosomeSpec &c : cobaltPrescan.chromosomes){
            cobaltAccumulator->addChromosome(c.name, c.length);
        }
    }

    // scanContigs 可能因 COBALT 而變長，amberSinks 的索引必須重新對齊
    amberSinks.resize(scanContigs.size(), nullptr);
    cobaltSinks.assign(scanContigs.size(), nullptr);
    if(params.cobaltEnabled()){
        for(std::size_t i = 0; i < scanContigs.size(); i++){
            std::map<std::string, int>::const_iterator found = cobaltContigLength.find(scanContigs[i]);
            if(found == cobaltContigLength.end()){
                continue;   // 此 contig 不在 COBALT 的清單內（非人類染色體）
            }
            cobaltSinks[i] = new cobalt::DepthSink(*cobaltAccumulator, scanContigs[i], found->second,
                    cobaltCfg.minMappingQuality, cobaltCfg.includeDuplicates);
        }
    }

    // loop all chromosome
    #pragma omp parallel for schedule(dynamic) num_threads(params.numThreads)
    for(int scanIdx = 0; scanIdx < static_cast<int>(scanContigs.size()); scanIdx++ ){

        // 取副本：VairiantGraph 的建構子要的是 std::string&（非 const）
        std::string contigName = scanContigs[scanIdx];
        std::time_t chrbegin = time(NULL);
        amber::ContigSink *amberSink = amberSinks[scanIdx];
        cobalt::DepthSink *cobaltSink = cobaltSinks[scanIdx];

        // get lase SNP variant position
        // scanContigs 的尾段可能是 AMBER 專屬的 contig，那些不在 snpFile 內。
        int lastSNPpos = (scanIdx < static_cast<int>(chrName.size()))
                ? snpFile.getLastSNP(contigName) : -1;

        // 共用走訪的右界
        int scanRightEdge = lastSNPpos;
        if( amberSink != nullptr ){
            scanRightEdge = std::max(scanRightEdge, amberSink->maxTaskEnd());
        }
        // COBALT 要每個 window 都被看到 ⇒ 右界推到整條 contig。
        // 放寬右界只會在尾端追加記錄，LongPhase-TO 自身的 read 集合由 direct_detect_alleles 內的閘門保持不變。
        if( cobaltSink != nullptr ){
            scanRightEdge = std::max(scanRightEdge, cobaltContigLength[contigName]);
        }

        // therer is no variant on SNP file.
        if( lastSNPpos == -1 ){
            // 沒有候選變異的 contig 仍必須被掃描給 AMBER／COBALT，只跳過 clip／graph／phasing。
            // BamParser 在此建不出來（建構子對空 variant map 直接 exit(1)），
            // 故走另一個進入點。
            if( (amberSink != nullptr || cobaltSink != nullptr) && scanRightEdge > 0 ){
                consumerOnlyContigScan(params.bamFile.front(), contigName, scanRightEdge,
                        threadPool, params, amberSink, cobaltSink);
            }
            continue;
        }

        ChrInfo &chrInfo = chrInfoMap[contigName];

	    // fetch chromosome string
        std::string chr_reference = fastaParser.chrString.at(contigName);
        // create a bam parser object and prepare to fetch varint from each vcf file
	    BamParser *bamParser = new BamParser(contigName, params.bamFile, snpFile, svFile, modFile, chr_reference);
        // use to store variant
        std::vector<ReadVariant> *readVariantVec = new std::vector<ReadVariant>();
        // run fetch variant process
        bamParser->direct_detect_alleles(lastSNPpos, scanRightEdge, threadPool, params, *readVariantVec, chrInfo.clipCount, chr_reference, amberSink, cobaltSink);
        // free memory
        delete bamParser;

        const bool hasPhasingVariant = std::any_of(
            readVariantVec->begin(),
            readVariantVec->end(),
            [](const ReadVariant &read) { return !read.variantVec.empty(); }
        );
        // BAM files are partial or no read supports a phasing variant on this chromosome.
        if(!hasPhasingVariant){
            delete readVariantVec;
            continue;
        }

        // create a clip object and prepare to detect Interval
        Clip *clip = new Clip(contigName);
        // get the interval of the genomic event
        clip->detectGenomicEventInterval(chrInfo.clipCount, chrInfo.largeGenomicEventInterval, chrInfo.smallGenomicEventRegion);
        // get the region of the LOH
        clip->detectLOHRegion(snpFile, chrInfo.LOHSegments);
        // free memory
        delete clip;

        // create a graph object and prepare to phasing.
        VairiantGraph *vGraph = new VairiantGraph(chr_reference, params, contigName);
        chrInfo.vGraph = vGraph;
        // trans read-snp info to edge info
        vGraph->addEdge(readVariantVec, chrInfo.LOHSegments);
        // 先 phasing、不投票：somaticCalling 移到 PURPLE 之後（見下方「PURPLE 之後投票」）。
        // 這次 phasing 只給 PURPLE 的 phased 段 BAF 用。節點 origin 先用 caller 的 FILTER 標
        // （tagSomatic：ClairS-TO PASS→SOMATIC），讓 caller 的 somatic 候選只用 ALT 連邊，不被當成
        // germline het 把同一條 hap 的 read 拆開（HG008 1.0 chr17p，E08）。不依賴投票，PURPLE 仍在投票前。
        vGraph->tagSomatic(snpFile.getVariants(contigName));
        vGraph->phasingProcess(chrInfo.posPhasingResult, chrInfo.LOHSegments, nullptr);
        std::cerr<< "(" << contigName << "," << difftime(time(NULL), chrbegin) << "s)";
    }

    // ---- AMBER postscan ----
    //
    // CP-A3 → CP-A9 與三個 stage 輸出。呼叫的是 amber_port 用的同一組函式。
    if(params.amberEnabled()){
        std::cerr << std::endl;

        // 每條染色體一個 sink，各自持有自己的計數。兩個計數器都是整數加總，
        // 與相加順序無關（BamEvidenceReader.cpp:284-289 的同一個論證）。
        amber::BamScanStats amberStats;
        for(amber::ContigSink *sink : amberSinks){
            if(sink == nullptr){
                continue;
            }
            amberStats.recordsConsumed += sink->stats().recordsConsumed;
            amberStats.nonAcgtnBases += sink->stats().nonAcgtnBases;
        }

        // recordsConsumed 的語義與 amber_port 不同：此處是「通過 slicer
        // filter 的 read 數」，amber_port 是「per-region 造訪次數」。刻意不重現，
        // 該欄位不進任何 checkpoint 或 stage 輸出。
        std::fprintf(stderr, "AMBER shared scan: consumed %llu reads (per-read, not per-region), "
                "non-ACGTN bases at evaluated positions: %llu\n",
                static_cast<unsigned long long>(amberStats.recordsConsumed),
                static_cast<unsigned long long>(amberStats.nonAcgtnBases));

        for(amber::ContigSink *sink : amberSinks){
            delete sink;
        }
        amberSinks.clear();

        begin = time(NULL);
        std::cerr<< "AMBER postscan ... ";
        amberResult = amber::postscan(amberCfg, amberPrescan.evidence, amberStats);
        std::cerr<< difftime(time(NULL), begin) << "s\n";
    }

    // ---- COBALT postscan ----
    //
    // CP-C6 → CP-C14 與三個 stage 輸出。呼叫的是 cobalt_port 用的同一組函式。
    // depths 由 accumulator 依 prescan 的 chromosomes 順序取出——**該順序取自
    // BAM header @SQ，與共用走訪的 contig 順序無關**，
    // 因此 scanContigs 的排法不影響 COBALT 的任何輸出。
    if(params.cobaltEnabled()){
        std::cerr << std::endl;

        for(cobalt::DepthSink *sink : cobaltSinks){
            delete sink;
        }
        cobaltSinks.clear();

        std::vector<cobalt::DepthReading> depths;
        for(const cobalt::ChromosomeSpec &c : cobaltPrescan.chromosomes){
            std::vector<cobalt::DepthReading> v =
                    cobaltAccumulator->getChromosomeReadDepths(c.name);
            depths.insert(depths.end(), std::make_move_iterator(v.begin()),
                    std::make_move_iterator(v.end()));
        }

        begin = time(NULL);
        std::cerr<< "COBALT postscan ... ";
        cobaltResult = cobalt::postscan(cobaltCfg, cobaltPrescan, depths);
        std::cerr<< difftime(time(NULL), begin) << "s\n";
    }

    // ---- PURPLE（記憶體接手）----
    //
    // PURPLE 不讀 BAM，所以不參與共用掃描；它接在 AMBER 與 COBALT 的 postscan
    // 之後，直接吃兩者的記憶體結果。buildInputsFromMemory 會重現寫檔端的四位
    // 小數捨入，因此這條路徑與「寫出五個 stage 檔案再讀回」等價——理由見
    // purple/PurpleInputAdapter.h。
    //
    // 染色體長度取自 cobaltPrescan.chromosomes，其來源是 BAM header @SQ
    // （cobalt/CobaltPipeline.cpp 的 loadChromosomes），因此不需要 -ref_genome。
    // PURPLE 的最佳解決定 purity（見下方「PURPLE → purity」），purity 又決定第二輪 phasing 與
    // methyl XGBoost refinement；phased 段 BAF 還需要第一輪 phasing 的結果。所以輸入在這裡備妥，
    // PURPLE 在第一輪 phasing（不投票）之後、投票與 refinement 之前執行。LOH 段在這裡先複製一份。
    purple::PipelineConfig purpleCfg;
    purple::InputData purpleInputs;
    purple::ChromosomeLengths purpleLengths;
    purple::LohFillInput purpleLohFill;
    {
        for(const cobalt::ChromosomeSpec &c : cobaltPrescan.chromosomes){
            purpleLengths[c.name] = c.length;
        }

        purpleCfg.sampleId = params.purpleSampleId.empty() ? params.amberSampleId : params.purpleSampleId;
        purpleCfg.ensemblDataDir = params.purpleEnsemblDataDir;
        purpleCfg.outputDir = params.purpleOutputDir;
        purpleCfg.threads = params.numThreads;
        purpleCfg.excludeAllosomes = params.purpleExcludeAllosomes;
        purpleCfg.lohTdfWindow = params.purpleLohTdfWindow;
        purpleCfg.scaleCorrection = params.purpleScaleCorrection;
        // refGenome 刻意留空：長度已由 lengths 提供。

        lp::CpDump::setDir(params.purpleCpDumpDir);
        purpleInputs = purple::buildInputsFromMemory(
                purpleCfg.sampleId,
                amberResult.bafs, amberResult.segmentation,
                cobaltResult.ratios, cobaltResult.segmentation,
                amberResult.contamination);
        // LOH 補回：LOH 段取自共用走訪中算好的 chrInfo.LOHSegments（與 --loh 寫出的
        // _LOH.bed 同一份資料，ParsingBam.cpp 的 writeLOHSegments），位點清單用
        // --amber-loci 的原始檔（不套 tumor-only blacklist，見 purple/PurpleLohFill.h）。
        if(params.purpleLohFill){
            for(const auto &entry : chrInfoMap){
                const std::string chromosome = lp::stripChrPrefix(entry.first);
                for(const auto &segment : entry.second.LOHSegments){
                    purpleLohFill.lohSpans[chromosome].push_back({segment.start, segment.end});
                }
            }
            purpleLohFill.panelPositions = purple::loadPanelPositions(params.amberLoci);
            purpleLohFill.minCoverage = params.purpleLohFillMinCoverage;
        }
    }

    // ---- PURPLE → purity ----
    // phased 段 BAF 取第一輪 phasing（不投票）的結果：先複製一份再 export（exportPhasingResult 只改寫傳入的
    // PosPhasingResult，不動 graph）。這份 phasing 不帶 somatic 連邊，與最終 export 不一定相同。取 VCF 會寫成
    // GT 0|1／1|0 且有 PS 的 SNV（ParsingBam.cpp writeLine：GT＝genotype[0]，PS＝phaseSet[0] + 1，
    // phaseSet ≤ 0 時寫 "."）。posPhasingResult 的 key 是 0-based，AMBER 是 1-based。
    std::cerr << std::endl;
    std::time_t purpleBegin = time(NULL);
    std::cerr << "PURPLE ... ";
    purple::PhasedSnvMap phased;
    if(params.purplePhasedBaf){
        std::vector<std::string> phasedChromosomes;
        for(const auto &entry : chrInfoMap){
            phasedChromosomes.push_back(entry.first);
            phased[lp::stripChrPrefix(entry.first)];
        }
        #pragma omp parallel for schedule(dynamic) num_threads(params.numThreads)
        for(int chrIdx = 0; chrIdx < static_cast<int>(phasedChromosomes.size()); chrIdx++){
            ChrInfo &chrInfo = chrInfoMap.at(phasedChromosomes[chrIdx]);
            PosPhasingResult firstRound = chrInfo.posPhasingResult;
            if(chrInfo.vGraph != nullptr){ chrInfo.vGraph->exportPhasingResult(firstRound, chrInfo.LOHSegments); }
            auto &target = phased.at(lp::stripChrPrefix(phasedChromosomes[chrIdx]));
            for(const auto &posEntry : firstRound){
                const PhasingResult &r = posEntry.second;
                if(r.type != SNP || r.genotype.empty() || r.phaseSet.empty() || r.phaseSet[0] <= 0){ continue; }
                if(r.genotype[0] != "0|1" && r.genotype[0] != "1|0"){ continue; }
                target[posEntry.first + 1] = {r.genotype[0] == "1|0", r.phaseSet[0]};
            }
        }
        // 診斷：PURPLE 實際吃到的 phased map（只在 --purple-cpdump-dir 時寫）。PS 照 VCF 寫法 +1，
        // 方便與輸出 VCF 的 GT／PS 直接比。
        if(lp::CpDump::enabled()){
            std::vector<lp::CpDump::Row> rows;
            for(const auto &chrEntry : phased){
                for(const auto &posEntry : chrEntry.second){
                    rows.push_back({chrEntry.first, posEntry.first,
                            chrEntry.first + "\t" + std::to_string(posEntry.first) + "\t"
                            + (posEntry.second.first ? "1|0" : "0|1") + "\t" + std::to_string(posEntry.second.second + 1)});
                }
            }
            lp::CpDump::writeSorted("CP-P0-phased-map", "chromosome\tposition\tGT\tPS", rows);
        }
    }
    // 聯合似然模型（TDF <= 0.9）要用寫進 cnv.somatic.tsv 的同一份 copy numbers（不影響 PURPLE 輸出）
    std::vector<purple::PurpleCopyNumber> purpleCopyNumbers;
    const purple::BestFit purpleFit = purple::runFromInputs(purpleCfg, purpleInputs, purpleLengths,
            params.purpleLohFill ? &purpleLohFill : nullptr, params.purplePhasedBaf ? &phased : nullptr,
            &purpleCopyNumbers);
    std::cerr<< difftime(time(NULL), purpleBegin) << "s\n";

    // purity 沿用舊介面的名稱，值是 tumor DNA fraction：TDF = p·ψ / (p·ψ + 2(1 − p))，
    // p、ψ 為 PURPLE 最佳解的 purity 與 ploidy。0.7／0.9 的 refinement 門檻定在這個尺度上。
    // 舊的 PurityCalculator（PhasingGraph.h）保留但不再呼叫。
    const double purplePurity = purpleFit.fit.purity;
    const double purplePloidy = purpleFit.fit.ploidy;
    const double purpleTdf = purplePurity * purplePloidy / (purplePurity * purplePloidy + 2 * (1 - purplePurity));
    std::cerr << "PURPLE purity " << purplePurity << ", ploidy " << purplePloidy
              << ", tumor DNA fraction " << purpleTdf << "\n";
    double purity = params.purity;
    if (purity < 0.0) {
        purity = purpleTdf;
    }
    std::cerr << std::endl;
    std::cerr << "purity: " << purity << (params.purity >= 0.0 ? " (--purity)" : "") << std::endl;

    const somatic_refinement::Plan refinementPlan =
        somatic_refinement::makeResolvedPlan(purity, params.enableMethylXgb);
    const bool highPurity = refinementPlan.convertNonGermlineToSomatic;
    const bool runMethylXgb = refinementPlan.runMethylXgb;

    // ---- PURPLE 之後投票 ----
    // 投票規則不變（somaticCalling 只讀三點計數、homozygous、origin，不讀 phasing 結果）。投票後重設
    // phasing 狀態再 phasing 一次，這次 phasing 帶 somatic 連邊，取代舊流程「投票後的第一輪」；後面的
    // TDF>0.9 第二輪／methyl refinement 沿用它的結果（與舊流程相同，第二輪不重設 LOH 段）。
    // 要重設的狀態：posPhasingResult、LOH 段的 startHapPos／endHaplotype（edgeConnectResult 改寫，
    // PhasingGraph.cpp:518、:521；值同 LOHSegment 建構子）、ploidyRatioMap。readHpMap 每次 phasing
    // 對每條 read 重寫，不必重設。--dot 的 dotResult 會累積兩次 phasing 的邊。
    {
        std::time_t voteBegin = time(NULL);
        std::cerr << "somatic calling after PURPLE, phasing again ... ";
        #pragma omp parallel for schedule(dynamic) num_threads(params.numThreads)
        for(int chrIdx = 0; chrIdx < static_cast<int>(chrName.size()); chrIdx++){
            ChrInfo &chrInfo = chrInfoMap[chrName[chrIdx]];
            VairiantGraph *vGraph = chrInfo.vGraph;
            if(vGraph == nullptr){
                continue;
            }
            // 第一輪 tagSomatic 標的 origin 清掉，回到原本流程投票前的狀態（somaticCalling 只會設 PON／SOMATIC，
            // 不會把 SOMATIC 改回）。
            vGraph->resetOrigin();
            if(!params.disableCalling){
                // run somatic calling algorithm
                vGraph->somaticCalling(snpFile.getVariants(chrName[chrIdx]));
            }else{
                vGraph->tagSomatic(snpFile.getVariants(chrName[chrIdx]));
            }
            chrInfo.posPhasingResult = PosPhasingResult();
            for(LOHSegment &segment : chrInfo.LOHSegments){
                segment.startHapPos = -1;
                segment.endHaplotype = HAPLOTYPE_UNDEFINED;
            }
            chrInfo.ploidyRatioMap.clear();
            // run main algorithm
            vGraph->phasingProcess(chrInfo.posPhasingResult, chrInfo.LOHSegments, &chrInfo.ploidyRatioMap);
        }
        std::cerr << difftime(time(NULL), voteBegin) << "s\n";
    }

    // ---- TDF <= 0.9：聯合似然模型（研究紀錄 2026-11-22 explore_lp_drops_to_pass_tp E52 規格、E56 實作）----
    // 混合版：pool＝ClairS-TO PASS 的 SNV ∪ 上面投票判 SOMATIC 的 SNV（限投票範圍）。pool 內由模型判定（post(S) > .5 且
    // 非 gnomAD 凍結），取代投票對 SNV 的判定與舊的 H／G 後置過濾；INDEL 沿用投票結果。錨點、phased het 記錄取自上面
    // 投票後 phasing 的 export（與舊流程的輸出 VCF 相同，也就是原型讀的 VCF）。判定寫回 graph 之後再 phasing 一次。
    // TDF > 0.9 不跑模型，流程與舊版相同。
    germline_filter::Inputs germlineInputs;
    germlineInputs.purpleAvailable = params.purpleEnabled();
    germlineInputs.purplePurity = purplePurity;
    germlineInputs.copyNumbers = &purpleCopyNumbers;
    germlineInputs.highPurity = highPurity;
    std::unique_ptr<ModelAnnotationSet> modelAnnotation;
    if(!highPurity && !params.disableCalling){
        modelAnnotation = runJointModel(params, snpFile, chrName, chrInfoMap, germlineInputs, fastaParser.chrString,
                                        purpleInputs.amberGender == purple::Gender::FEMALE, purpleTdf);
    }

    if(runMethylXgb){
        std::cerr << "run embedded methyl XGBoost refinement ... ";
        std::vector<MethylXgbApplySummary> methylXgbSummaries(chrName.size());
        #pragma omp parallel for schedule(dynamic) num_threads(params.numThreads)
        for(int chrIdx = 0; chrIdx < static_cast<int>(chrName.size()); chrIdx++){
            ChrInfo &chrInfo = chrInfoMap[chrName[chrIdx]];
            if(chrInfo.vGraph == nullptr) {
                continue;
            }
            methylXgbSummaries[chrIdx] = chrInfo.vGraph->refineSomaticWithMethylXgb();
        }

        MethylXgbApplySummary methylXgbSummary;
        for(const auto &summary : methylXgbSummaries){
            methylXgbSummary.applied += summary.applied;
            methylXgbSummary.somatic += summary.somatic;
            methylXgbSummary.nonSomatic += summary.nonSomatic;
        }
        std::cerr << methylXgbSummary.applied << " predictions, "
                  << methylXgbSummary.somatic << " somatic, "
                  << methylXgbSummary.nonSomatic << " non-somatic\n";
    }
    else if(params.enableMethylXgb){
        std::cerr << "skip methyl XGBoost refinement: purity " << purity
                  << " > " << somatic_refinement::kMethylXgbMaxPurity << "\n";
    }
    if(highPurity){
        std::cerr << "convert non-PON variants to somatic for high-purity sample" << std::endl;
    }
    if(refinementPlan.rerunPhasing){
        std::cerr << "second round phasing, ";
    }
    std::cerr << "export phasing result" << std::endl;

    #pragma omp parallel for schedule(dynamic) num_threads(params.numThreads)
    for(std::vector<std::string>::iterator chrIter = chrName.begin(); chrIter != chrName.end() ; chrIter++ ){
        std::time_t chrbegin = time(NULL);
        ChrInfo &chrInfo = chrInfoMap[*chrIter];
        if(chrInfo.vGraph == nullptr)continue;

        VairiantGraph *vGraph = chrInfo.vGraph;
        if(runMethylXgb){
            // reset phasing result
            chrInfo.posPhasingResult = PosPhasingResult();
            // run main algorithm after methyl XGBoost somatic refinement
            vGraph->phasingProcess(chrInfo.posPhasingResult, chrInfo.LOHSegments, nullptr);
        }
        else if(highPurity){
            // convert non-pon variants to somatic variants
            vGraph->convertNonGermlineToSomatic();
            // reset phasing result
            chrInfo.posPhasingResult = PosPhasingResult();
            // run main algorithm
            vGraph->phasingProcess(chrInfo.posPhasingResult, chrInfo.LOHSegments, nullptr);
        }
        // export phasing result
        vGraph->exportPhasingResult(chrInfo.posPhasingResult, chrInfo.LOHSegments);
        // generate dot file
        if(params.generateDot){
            vGraph->writingDotFile((*chrIter));
        }

        // release the memory used by the object.
        vGraph->destroy();
        delete vGraph;

        std::cerr<< "(" << (*chrIter) << "," << difftime(time(NULL), chrbegin) << "s)";
    }
    hts_tpool_destroy(threadPool.pool);

    // Transfer phasing results from chrInfoMap to chrPhasingResult
    ChrPhasingResult chrPhasingResult;
    for (const auto& chrInfo : chrInfoMap) {
        chrPhasingResult[chrInfo.first] = chrInfo.second.posPhasingResult;
    }

    std::cerr<< "\nparsing total:  " << difftime(time(NULL), begin) << "s\n";

    // ---- germline 後置過濾（GermlineFilter.h）：PURPLE 之後、寫 VCF 之前，用同一份 BAM 與 PURPLE 結果。
    // 關閉時（--disable-germline-filter）不呼叫，寫檔走原路徑。
    // TDF <= 0.9 的 H／G 移除已由上面的聯合似然模型取代；這裡只剩 TDF > 0.9 的 gnomAD 步驟。
    GermlineRelabelSet germlineRelabel;
    if(params.germlineFilter && highPurity){
        std::time_t germlineBegin = time(NULL);
        germline_filter::run(params, snpFile, chrPhasingResult, germlineInputs, germlineRelabel);
        snpFile.setGermlineRelabel(&germlineRelabel);
        std::cerr << "germline filter total: " << difftime(time(NULL), germlineBegin) << "s\n";
    }

    // write result to file
    GenomicWriter genomicWriter(params.resultPrefix, chrName, chrInfoMap);
    genomicWriter.measureTime("LOH", params.outputLOH, [&]() { genomicWriter.writeLOH(); });
    genomicWriter.measureTime("SGE", params.outputSGE, [&]() { genomicWriter.writeSGE(); });
    genomicWriter.measureTime("LGE", params.outputLGE, [&]() { genomicWriter.writeLGE(); });
    genomicWriter.measureTime("GE", params.outputGE, [&]() { genomicWriter.writeAllEvents(); });
    snpFile.setModelAnnotation(modelAnnotation.get());
    genomicWriter.measureTime("SNP", true, [&]() { snpFile.writeResult(chrPhasingResult, purity); });
    if(params.germlineFilter && highPurity && germlineRelabel.gtFallback > 0){
        std::cerr << "germline filter: " << germlineRelabel.gtFallback << " relabeled records had a phased input GT, written as 0/1\n";
    }
    genomicWriter.measureTime("SV", params.svFile != "", [&]() { svFile.writeResult(chrPhasingResult, purity); });
    genomicWriter.measureTime("MOD", params.modFile != "", [&]() { modFile.writeResult(chrPhasingResult, purity); });

    std::cerr<< "\ntotal process: " << difftime(time(NULL), processBegin) << "s\n";

    return;
};

PhasingProcess::~PhasingProcess(){
};

