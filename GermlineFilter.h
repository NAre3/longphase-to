#ifndef GERMLINE_FILTER_H
#define GERMLINE_FILTER_H

// PURPLE 之後的 germline 後置過濾，以及聯合似然模型的輸入蒐集。
//
//   TDF > kHighPurityThreshold（run）：GT 挑到的 SNV 中 gnomAD AC>=2 者改標（E15）。被判 germline 的紀錄
//     FILTER 改為 LP_germlineHG，GT 欄改用未 phased 的寫法（ParsingBam.cpp buildDataLine）。
//   TDF <= kHighPurityThreshold（collectModelInputs）：原本的 H／G 移除（E09 HG9GNu）由聯合似然模型取代
//     （研究紀錄 2026-11-22 explore_lp_drops_to_pass_tp E52／E56）。共用的部分照離線版規則：
//     - 錨點（投票後 phasing 輸出的 LP_PON、GT 0|1／1|0、PS 有值的 SNV）先用 PURPLE 的 p、段 CN 判偽 het（E08），排除；
//     - 重讀 BAM，算 pool 每點的逐 hap 四格表（E03 count_hap），同一次走訪做段內逐 read 指派（E36）；
//     - err、ε 由對照錨點估（E06 v2）；H／G 可判性只用來判 gnomAD 凍結（兩者都不可判且 AC>=2）。

#include <string>
#include <vector>

#include "ParsingBam.h"
#include "PhasingProcess.h"
#include "purple/PurpleTypes.h"
#include "JointModel.h"

#include <map>

namespace germline_filter {

struct Inputs {
    // PURPLE 是否有結果（沒有時 H／G 不作用）
    bool purpleAvailable = false;
    // PURPLE 最佳解的 purity（未捨入；內部依 purity.tsv 的 "%.4f" 取值）
    double purplePurity = 0;
    // 寫進 cnv.somatic.tsv 的同一份 copy numbers
    const std::vector<purple::PurpleCopyNumber> *copyNumbers = nullptr;
    // 與 convertNonGermlineToSomatic 同一個判斷（SomaticRefinementPolicy.h）
    bool highPurity = false;
};

// TDF > 0.9 的 gnomAD 步驟，把要改標籤的 SNV 填進 relabel。log 寫到 stderr。
void run(const PhasingParameters &params, SnpParser &snpFile, ChrPhasingResult &chrPhasingResult,
         const Inputs &inputs, GermlineRelabelSet &relabel);

// 聯合似然模型的輸入（TDF <= 0.9）
struct ModelInputs {
    double p = 0, eps = 0;                       // PURPLE purity（四位小數）、讀錯鹼基 ε
    std::vector<joint_model::PointInput> pts;    // pool 每點
    std::vector<char> voteYes;                   // 投票後 phasing 的輸出為 PASS
    std::vector<int> hgPath;                     // 0 H 可判、1 G 可判、2 都不可判
    std::vector<long> ac;                        // gnomAD AC（只查都不可判的點；-1＝沒查或沒命中）
    std::vector<joint_model::HmmSegment> segs;   // chr1–22、X 的 PURPLE 段
    std::map<std::string, std::vector<joint_model::HmmRead>> reads;
    std::map<std::string, std::vector<joint_model::HmmAnchor>> anchors;
    joint_model::PhasedCount phased;
    std::vector<std::string> chromOrder;
    double sexRatio = 0;
    bool male = false;
};
// votePhased：投票後 phasing 的 export 副本（與舊流程輸出 VCF 相同的 GT／PS／FILTER）。
// chrString：reference（FastaParser）。PURPLE 沒有結果時回傳 false。
bool collectModelInputs(const PhasingParameters &params, SnpParser &snpFile, ChrPhasingResult &votePhased,
                        const Inputs &inputs, const std::map<std::string, std::string> &chrString, ModelInputs &out);

}

#endif
