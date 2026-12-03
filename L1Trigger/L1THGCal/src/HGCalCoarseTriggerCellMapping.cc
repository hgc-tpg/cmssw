#include "L1Trigger/L1THGCal/interface/HGCalCoarseTriggerCellMapping.h"
#include "DataFormats/ForwardDetId/interface/HGCalTriggerDetId.h"
#include "DataFormats/ForwardDetId/interface/HGCalTriggerModuleDetId.h"

HGCalCoarseTriggerCellMapping::HGCalCoarseTriggerCellMapping(const std::vector<unsigned>& ctcSize)
    : ctcSize_(ctcSize) {}

const std::map<int, int> HGCalCoarseTriggerCellMapping::kSplit_ = {
    {kCTCsizeIndividual_, kSplit_Individual_},
    {kCTCsizeVeryFine_, kSplit_VeryFine_},
    {kCTCsizeFine_, kSplit_Fine_},
    {kCTCsizeMid_, kSplit_Mid_},
    {kCTCsizeCoarse_, kSplit_Coarse_},
};

const std::map<int, int> HGCalCoarseTriggerCellMapping::kSplit_Scin_ = {
    {kCTCsizeIndividual_, kSplit_Scin_Individual_},
    {kCTCsizeVeryFine_, kSplit_Scin_VeryFine_},
    {kCTCsizeFine_, kSplit_Scin_Fine_},
    {kCTCsizeMid_, kSplit_Scin_Mid_},
    {kCTCsizeCoarse_, kSplit_Scin_Coarse_},
};

void HGCalCoarseTriggerCellMapping::checkSizeValidity() const {
  unsigned nThickness = triggerTools_.nSiWaferTypes() + 1;  // +1 for scintillator
  if (ctcSize_.size() != (kNHGCalLayersMax_ + 1) * nThickness) {
    throw cms::Exception("HGCTriggerParameterError")
        << "Inconsistent size of coarse trigger cell size vector " << ctcSize_.size();
  }
  for (auto ctcSize : ctcSize_) {
    if (ctcSize != kCTCsizeFine_ && ctcSize != kCTCsizeCoarse_ && ctcSize != kCTCsizeMid_ &&
        ctcSize != kCTCsizeVeryFine_ && ctcSize != kCTCsizeIndividual_) {
      throw cms::Exception("HGCTriggerParameterError")
          << "Coarse Trigger Cell should be of size " << kCTCsizeIndividual_ << " or " << kCTCsizeVeryFine_ << " or "
          << kCTCsizeFine_ << " or " << kCTCsizeMid_ << " or " << kCTCsizeCoarse_;
    }
  }
}

uint32_t HGCalCoarseTriggerCellMapping::getRepresentativeDetId(uint32_t tcid) const {
  uint32_t representativeid = 0;
  //Firstly get coarse trigger cell Id
  uint32_t ctcId = getCoarseTriggerCellId(tcid);
  //Get list of the constituent TCs, and choose (arbitrarily) the first one
  representativeid = getConstituentTriggerCells(ctcId).at(0);
  if (triggerTools_.getTriggerGeometry()->validTriggerCell(representativeid)) {
    return representativeid;
  } else {
    return tcid;
  }
}

uint32_t HGCalCoarseTriggerCellMapping::getCoarseTriggerCellId(uint32_t detid) const {
  uint32_t stcid = 0;
  uint32_t detector = DetId(detid).det();
  if (detector == DetId::HGCalTrigger || detector == DetId::HGCalHSc) {
    unsigned tcSplit = getCoarseTriggerCellSplit(detid);
    if (triggerTools_.isScintillator(detid)) {
      stcid = (detid & kHGCalScinCellMaskInv_) | tcSplit;
    } else {
      stcid = (detid & kHGCalCellMaskInv_) | tcSplit;
    }
  }
  return stcid;
}

uint32_t HGCalCoarseTriggerCellMapping::getCoarseTriggerCellSplit(uint32_t detid) const {
  uint32_t tcSplit = 0;
  uint32_t detector = DetId(detid).det();
  if (detector == DetId::HGCalTrigger || detector == DetId::HGCalHSc) {
    unsigned int layer = triggerTools_.layerWithOffset(detid);
    int thickness = triggerTools_.thicknessIndex(detid);
    int ctcSize = ctcSize_.at(thickness * kNHGCalLayersMax_ + layer);
    if (triggerTools_.isScintillator(detid)) {
      HGCScintillatorDetId tc_Id(detid);
      uint32_t modid = triggerTools_.getTriggerGeometry()->getModuleFromTriggerCell(detid);
      unsigned firstTcRingInModule = triggerTools_.getTriggerGeometry()->scintillatorModuleFirstTcEta(modid);
      // Shift TC eta/ring to a module internal indexing
      unsigned ieta = tc_Id.ietaAbs() - firstTcRingInModule + 1;
      if (ieta > kHGCalScinModuleRadiusMaskInv_) {
        throw cms::Exception("HGCTriggerCoarseTriggerCellMappingError")
            << "Scintillator Coarse TC ring index (" << ieta << ") larger than the max value that can be encoded ("
            << kHGCalScinModuleRadiusMaskInv_ << ")";
      }
      unsigned modeta = HGCalTriggerModuleDetId(modid).eta();
      if (modeta > 1) {
        throw cms::Exception("HGCTriggerCoarseTriggerCellMappingError")
            << "Scintillator module ring index >1 (" << modeta << ")";
      }
      // Use the MSB of the eta/ring field to store the module index
      ieta = ieta | (modeta << kHGCalScinModuleRadiusOffset_);

      //  |EEEEEEEE|PPPPPPPPP|
      // &|11111111|111111111| (individual cells)
      // &|11111111|111111110| (CTC2)
      // &|11111110|111111110| (CTC4)
      // &|11111110|111111100| (CTC8)
      // &|11111100|111111100| (CTC16)
      tcSplit =
          (((ieta - 1) << HGCScintillatorDetId::kHGCalRadiusOffset) | (tc_Id.iphi() - 1)) & kSplit_Scin_.at(ctcSize);

    } else {
      HGCalTriggerDetId tc_Id(detid);

      const int typeThreeROCs = 1;
      int uPrime = 0;
      int vPrime = 0;
      int rocnum = detIdToROC_.getROCNumber(tc_Id.triggerCellU(), tc_Id.triggerCellV(), typeThreeROCs);

      if (rocnum == kRoc0deg_) {
        uPrime = tc_Id.triggerCellU();
        vPrime = tc_Id.triggerCellV() - tc_Id.triggerCellU();

      } else if (rocnum == kRoc120deg_) {
        uPrime = tc_Id.triggerCellU() - tc_Id.triggerCellV() - 1;
        vPrime = tc_Id.triggerCellV();

      } else if (rocnum == kRoc240deg_) {
        uPrime = tc_Id.triggerCellV() - kRotate4_;
        vPrime = kRotate7_ - tc_Id.triggerCellU();
      }

      //  |RR|UU|VV|
      // &   |11|11| (individual cells)
      // &   |10|11| (CTC2)
      // &   |01|01| (CTC4)
      // &   |00|10| (CTC8)
      // &   |00|00| (CTC16)
      tcSplit = (rocnum << kRocShift_) | ((uPrime << kUShift_ | vPrime) & kSplit_.at(ctcSize));
    }
  }
  return tcSplit;
}

std::vector<uint32_t> HGCalCoarseTriggerCellMapping::getConstituentTriggerCells(uint32_t ctcId) const {
  int thickness = triggerTools_.thicknessIndex(ctcId);
  unsigned int layer = triggerTools_.layerWithOffset(ctcId);
  int ctcSize = ctcSize_.at(thickness * kNHGCalLayersMax_ + layer);

  std::vector<uint32_t> output_ids;
  DetId tc_Id(ctcId);

  if (tc_Id.det() == DetId::HGCalTrigger || tc_Id.det() == DetId::HGCalHSc) {
    if (triggerTools_.isScintillator(ctcId)) {
      HGCScintillatorDetId id(ctcId);
      unsigned ieta = id.ietaAbs();
      // Retrieve module ring/eta index, stored in the MSB of the ieta field
      // This is needed to get the index of the first TC in this module
      // This is used later to shift the TC ring from module internal indexing to absolute indexing
      unsigned modeta = (ieta & kHGCalScinModuleRadiusMask_) >> kHGCalScinModuleRadiusOffset_;
      HGCalTriggerModuleDetId modid(
          HGCalTriggerSubdetector::HGCalHScTrigger, id.zside(), id.type(), id.layer(), 0, modeta, 0);
      unsigned firstTcRingInModule = triggerTools_.getTriggerGeometry()->scintillatorModuleFirstTcEta(modid);
      ieta = (ieta & kHGCalScinModuleRadiusMaskInv_);
      uint32_t tcSplit = ((ieta << HGCScintillatorDetId::kHGCalRadiusOffset) | id.iphi());
      ctcId = (ctcId & kHGCalScinCellMaskInv_) | tcSplit;
      int splitInv = ~(kHGCalScinCellMaskInv_ | kSplit_Scin_.at(ctcSize));
      for (int i = 0; i < splitInv + 1; i++) {
        if ((i & splitInv) != i)
          continue;

        HGCScintillatorDetId prime = (ctcId | i);
        // Shift the TC ring from module internal indexing back to its absolute indexing
        unsigned tc_ieta = prime.iradiusAbs() + firstTcRingInModule - 1;
        unsigned outid = (ctcId & kHGCalScinCellMaskInv_) |
                         (((tc_ieta + 1) << HGCScintillatorDetId::kHGCalRadiusOffset) | (prime.iphi() + 1));

        // Check TC validity and only keep TCs that are in the correct module
        unsigned tcmodeta =
            HGCalTriggerModuleDetId(triggerTools_.getTriggerGeometry()->getModuleFromTriggerCell(outid)).eta();
        if (triggerTools_.getTriggerGeometry()->validTriggerCell(outid) && tcmodeta == modeta) {
          output_ids.emplace_back(outid);
        }
      }

    } else {
      int splitInv = ~(kSTCidMaskInv_ | kSplit_.at(ctcSize));
      for (int i = 0; i < splitInv + 1; i++) {
        if ((i & splitInv) != i)
          continue;
        int uPrime = ((ctcId | i) >> kUShift_) & kUMask_;
        int vPrime = ((ctcId | i) >> kVShift_) & kVMask_;
        int rocnum = (ctcId >> kRocShift_) & kRocMask_;

        int u = 0;
        int v = 0;

        if (rocnum == kRoc0deg_) {
          u = uPrime;
          v = vPrime + u;
        } else if (rocnum == kRoc120deg_) {
          u = uPrime + vPrime + 1;
          v = vPrime;
        } else if (rocnum == kRoc240deg_) {
          u = kRotate7_ - vPrime;
          v = uPrime + kRotate4_;
        }

        uint32_t outid = ctcId & kHGCalCellMaskInv_;
        outid |= (((u & HGCalTriggerDetId::kHGCalCellUMask) << HGCalTriggerDetId::kHGCalCellUOffset) |
                  ((v & HGCalTriggerDetId::kHGCalCellVMask) << HGCalTriggerDetId::kHGCalCellVOffset));

        if (triggerTools_.getTriggerGeometry()->validTriggerCell(outid)) {
          output_ids.emplace_back(outid);
        }
      }
    }
  }
  return output_ids;
}

GlobalPoint HGCalCoarseTriggerCellMapping::getCoarseTriggerCellPosition(uint32_t ctcId) const {
  std::vector<uint32_t> constituentTCs = getConstituentTriggerCells(ctcId);
  Basic3DVector<float> average_vector(0., 0., 0.);

  for (const auto constituent : constituentTCs) {
    average_vector += triggerTools_.getTCPosition(constituent).basicVector();
  }

  GlobalPoint average_point(average_vector / constituentTCs.size());
  return average_point;
}
