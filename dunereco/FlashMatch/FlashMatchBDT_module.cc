/**
 * \file FlashMatchBDT_module.cc
 *
 * \brief LArSoft art::EDProducer module for charge-light matching using an
 *        XGBoost BDT model (see FlashMatchBDTAlg).
 *
 * Reconstructs interaction T0 and establishes associations between
 * recob::PFParticle, anab::T0, and recob::OpFlash.
 *
 * What is read follows from the configured features: the OpHits of each flash
 * (OpFlash-OpHit associations of the flash producer) only if hit-based features
 * are used; their PDs are then located with the geometry (on a TPC cathode, or below
 * or above the detector centre). If the features use a charge position, each primary PFParticle is
 * matched with its vertex (or SpacePoint centroid). Otherwise the match is the same
 * for all PFParticles: one T0 per event, associated with every primary PFParticle,
 * and kept without PFParticle if MatchWithoutPFParticle is set.
 *
 * \author Pierre Granger (pierre.granger@cern.ch)
 * \date 2026
 */

#include "art/Framework/Core/EDProducer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "art/Framework/Services/Registry/ServiceHandle.h"
#include "art/Persistency/Common/PtrMaker.h"
#include "canvas/Persistency/Common/FindManyP.h"
#include "canvas/Utilities/InputTag.h"
#include "cetlib_except/exception.h"
#include "fhiclcpp/ParameterSet.h"
#include "messagefacility/MessageLogger/MessageLogger.h"

#include "larcore/CoreUtils/ServiceUtil.h"
#include "larcore/Geometry/Geometry.h"
#include "larcore/Geometry/WireReadout.h"
#include "larcorealg/Geometry/GeometryCore.h"
#include "larcorealg/Geometry/OpDetGeo.h"
#include "larcorealg/Geometry/TPCGeo.h"
#include "lardataalg/Utilities/quantities/spacetime.h"
#include "lardataobj/AnalysisBase/T0.h"
#include "lardataobj/RecoBase/OpFlash.h"
#include "lardataobj/RecoBase/OpHit.h"
#include "lardataobj/RecoBase/PFParticle.h"
#include "lardataobj/RecoBase/Vertex.h"
#include "lardataobj/RecoBase/SpacePoint.h"

#include "FlashMatchBDTAlg.h"

#include <algorithm>
#include <limits>
#include <memory>
#include <vector>

namespace flashmatch {

namespace {

  /// T0 of a matched flash, with the BDT score as confidence. anab::T0 is in ns, recob::OpFlash in us.
  anab::T0 MakeT0(MatchResult const& res, int id)
  {
    using util::quantities::microsecond;
    using util::quantities::nanosecond;
    const nanosecond time = microsecond{res.flash_time}.convertInto<nanosecond>();
    return anab::T0(time.value(), 1, res.flash_idx, id, res.bdt_score);
  }

  /// Whether the PD centred at p is on a TPC cathode: the face of the TPC active volumes nearest to it is a cathode
  bool OnCathode(geo::GeometryCore const& geom, geo::Point_t const& p)
  {
    auto outside = [](double v, double lo, double hi) { return v < lo ? v - lo : (v > hi ? v - hi : 0.); };
    double nearest = std::numeric_limits<double>::max();
    bool cathode = false;
    for (auto const& tpc : geom.Iterate<geo::TPCGeo>()) {
      auto const& box = tpc.ActiveBoundingBox();
      const geo::Vector_t out{outside(p.X(), box.MinX(), box.MaxX()), outside(p.Y(), box.MinY(), box.MaxY()),
                              outside(p.Z(), box.MinZ(), box.MaxZ())};
      if (out.R() >= nearest) continue;
      nearest = out.R();
      const double along = out.Dot(tpc.DriftDir());   // < 0 on the cathode side
      cathode = along < 0. && 2. * along * along > out.Mag2();
    }
    return cathode;
  }

  /// The PD of each op channel (index), at its centre: on a cathode, or below or above the detector centre in y
  std::vector<FlashHit> PDsOfOpChannels()
  {
    auto const& geom = *lar::providerFrom<geo::Geometry>();
    auto const& wireReadout = art::ServiceHandle<geo::WireReadout const>()->Get();
    double ymin = std::numeric_limits<double>::max(), ymax = std::numeric_limits<double>::lowest();
    for (auto const& tpc : geom.Iterate<geo::TPCGeo>()) {
      ymin = std::min(ymin, tpc.ActiveBoundingBox().MinY());
      ymax = std::max(ymax, tpc.ActiveBoundingBox().MaxY());
    }
    const double ycentre = 0.5 * (ymin + ymax);
    std::vector<FlashHit> pds(wireReadout.MaxOpChannel() + 1);
    for (unsigned int ch = 0; ch < pds.size(); ++ch) {
      if (!wireReadout.IsValidOpChannel(ch)) continue;
      auto const c = wireReadout.OpDetGeoFromOpChannel(ch).GetCenter();
      FlashHit& pd = pds[ch];
      pd.y = c.Y();
      pd.z = c.Z();
      pd.channel = static_cast<int>(ch);
      pd.region = OnCathode(geom, c) ? PDRegion::Cathode : (c.Y() < ycentre ? PDRegion::NegY : PDRegion::PosY);
    }
    return pds;
  }

} // namespace

class FlashMatchBDT : public art::EDProducer {
public:
  explicit FlashMatchBDT(fhicl::ParameterSet const& p);

  FlashMatchBDT(FlashMatchBDT const&) = delete;
  FlashMatchBDT(FlashMatchBDT&&) = delete;
  FlashMatchBDT& operator=(FlashMatchBDT const&) = delete;
  FlashMatchBDT& operator=(FlashMatchBDT&&) = delete;

  void produce(art::Event& evt) override;

private:
  std::vector<std::vector<FlashHit>> GetFlashHits(art::Event const& evt,
                                                  art::Handle<std::vector<recob::OpFlash>> const& flashHandle) const;
  void StoreEventT0(art::Event const& evt,
                    art::Handle<std::vector<recob::OpFlash>> const& flashHandle,
                    MatchResult const& res,
                    std::vector<anab::T0>& t0Col,
                    art::Assns<recob::PFParticle, anab::T0>& pfpT0Assn,
                    art::Assns<anab::T0, recob::OpFlash>& t0FlashAssn) const;

  art::InputTag fFlashModuleLabel;
  art::InputTag fPFParticleModuleLabel;
  art::InputTag fSpacePointModuleLabel;
  bool fSelectPrimaryOnly;
  bool fMatchWithoutPFParticle;   ///< Without charge features: keep the T0 of events without PFParticle

  FlashMatchBDTAlg fBDTAlg;
  std::vector<FlashHit> fOpChannelPDs;   ///< Hit features: PD of each op channel (see PDsOfOpChannels)
};

FlashMatchBDT::FlashMatchBDT(fhicl::ParameterSet const& p)
  : EDProducer{p}
  , fFlashModuleLabel(p.get<art::InputTag>("FlashModuleLabel", "opflash"))
  , fPFParticleModuleLabel(p.get<art::InputTag>("PFParticleModuleLabel", "pandora"))
  , fSpacePointModuleLabel(p.get<art::InputTag>("SpacePointModuleLabel", "pandora"))
  , fSelectPrimaryOnly(p.get<bool>("SelectPrimaryOnly", true))
  , fMatchWithoutPFParticle(p.get<bool>("MatchWithoutPFParticle", false))
  , fBDTAlg(p.get<fhicl::ParameterSet>("BDTAlg", fhicl::ParameterSet{}))
{
  if (fBDTAlg.UsesHits()) fOpChannelPDs = PDsOfOpChannels();
  produces<std::vector<anab::T0>>();
  produces<art::Assns<recob::PFParticle, anab::T0>>();
  produces<art::Assns<anab::T0, recob::OpFlash>>();
}

void FlashMatchBDT::produce(art::Event& evt)
{
  auto t0Col = std::make_unique<std::vector<anab::T0>>();
  auto pfpT0Assn = std::make_unique<art::Assns<recob::PFParticle, anab::T0>>();
  auto t0FlashAssn = std::make_unique<art::Assns<anab::T0, recob::OpFlash>>();

  // Retrieve OpFlashes
  art::Handle<std::vector<recob::OpFlash>> flashHandle;
  if (!evt.getByLabel(fFlashModuleLabel, flashHandle) || !flashHandle.isValid() || flashHandle->empty()) {
    mf::LogDebug("FlashMatchBDT") << "No OpFlashes found with label " << fFlashModuleLabel.encode();
    evt.put(std::move(t0Col));
    evt.put(std::move(pfpT0Assn));
    evt.put(std::move(t0FlashAssn));
    return;
  }

  // Candidate flashes; the hits are only read if the configured features need them
  std::vector<std::vector<FlashHit>> hits;
  if (fBDTAlg.UsesHits()) hits = GetFlashHits(evt, flashHandle);
  const std::vector<Candidate> candidates = fBDTAlg.SelectCandidates(*flashHandle, &hits);

  // Features without charge position: the match is the same for every PFParticle
  if (!fBDTAlg.UsesCharge()) {
    StoreEventT0(evt, flashHandle, fBDTAlg.Match(candidates, 0., 0., false), *t0Col, *pfpT0Assn, *t0FlashAssn);
    evt.put(std::move(t0Col));
    evt.put(std::move(pfpT0Assn));
    evt.put(std::move(t0FlashAssn));
    return;
  }

  // Retrieve PFParticles
  art::Handle<std::vector<recob::PFParticle>> pfpHandle;
  if (!evt.getByLabel(fPFParticleModuleLabel, pfpHandle) || !pfpHandle.isValid() || pfpHandle->empty()) {
    mf::LogDebug("FlashMatchBDT") << "No PFParticles found with label " << fPFParticleModuleLabel.encode();
    evt.put(std::move(t0Col));
    evt.put(std::move(pfpT0Assn));
    evt.put(std::move(t0FlashAssn));
    return;
  }

  // Look up Vertex associations
  art::FindManyP<recob::Vertex> pfpToVertex(pfpHandle, evt, fPFParticleModuleLabel);

  // Look up SpacePoint associations (for the centroid fallback if configured)
  std::unique_ptr<art::FindManyP<recob::SpacePoint>> pfpToSpacePoint;
  FlashMatchBDTAlg::SpacePointsOf spacePointsOf;
  if (fBDTAlg.GetConfig().fallback_to_charge) {
    pfpToSpacePoint = std::make_unique<art::FindManyP<recob::SpacePoint>>(pfpHandle, evt, fSpacePointModuleLabel);
    if (pfpToSpacePoint->isValid()) {
      spacePointsOf = [&pfpToSpacePoint](size_t i) {
        std::vector<const recob::SpacePoint*> sps;
        for (auto const& sp : pfpToSpacePoint->at(i)) {
          if (sp) sps.push_back(sp.get());
        }
        return sps;
      };
    }
  }

  art::PtrMaker<anab::T0> makeT0Ptr{evt};

  for (size_t iPfp = 0; iPfp < pfpHandle->size(); ++iPfp) {
    const auto& pfp = (*pfpHandle)[iPfp];

    if (fSelectPrimaryOnly && !pfp.IsPrimary()) {
      continue;
    }

    const recob::Vertex* vertex = nullptr;
    if (pfpToVertex.isValid() && !pfpToVertex.at(iPfp).empty()) vertex = pfpToVertex.at(iPfp).front().get();
    const auto charge = fBDTAlg.ChargePosition(*pfpHandle, iPfp, vertex, spacePointsOf);
    if (!charge) {
      continue;
    }

    // Run matching algorithm
    MatchResult res = fBDTAlg.Match(candidates, charge->first, charge->second, true);

    if (res.matched) {
      const int t0_id = static_cast<int>(t0Col->size());
      t0Col->push_back(MakeT0(res, t0_id));

      art::Ptr<anab::T0> t0Ptr = makeT0Ptr(t0_id);
      art::Ptr<recob::PFParticle> pfpPtr(pfpHandle, iPfp);
      art::Ptr<recob::OpFlash> flashPtr(flashHandle, res.flash_idx);

      pfpT0Assn->addSingle(pfpPtr, t0Ptr);
      t0FlashAssn->addSingle(t0Ptr, flashPtr);

      mf::LogDebug("FlashMatchBDT") << "Matched PFParticle #" << pfp.Self()
                                    << " to OpFlash #" << res.flash_idx
                                    << " (T0 = " << t0Col->back().Time() << " ns, BDT = " << res.bdt_score
                                    << ", PE = " << res.pe << ", chi2 = " << res.chi2 << ")";
    }
  }

  evt.put(std::move(t0Col));
  evt.put(std::move(pfpT0Assn));
  evt.put(std::move(t0FlashAssn));
}

std::vector<std::vector<FlashHit>> FlashMatchBDT::GetFlashHits(art::Event const& evt,
                                                               art::Handle<std::vector<recob::OpFlash>> const& flashHandle) const
{
  // OpHits of each flash, placed at the centre of their photon detector
  art::FindManyP<recob::OpHit> flashToHits(flashHandle, evt, fFlashModuleLabel);
  std::vector<std::vector<FlashHit>> hits(flashHandle->size());
  for (size_t i = 0; i < flashHandle->size(); ++i) {
    for (auto const& hit : flashToHits.at(i)) {
      const int ch = hit->OpChannel();
      if (ch < 0 || static_cast<size_t>(ch) >= fOpChannelPDs.size() || fOpChannelPDs[ch].channel != ch) {
        throw cet::exception("FlashMatchBDT") << "OpHit on op channel " << ch << ", not in the geometry\n";
      }
      FlashHit h = fOpChannelPDs[ch];
      h.pe = hit->PE();
      h.time = hit->PeakTime();
      hits[i].push_back(h);
    }
  }
  return hits;
}

void FlashMatchBDT::StoreEventT0(art::Event const& evt,
                                 art::Handle<std::vector<recob::OpFlash>> const& flashHandle,
                                 MatchResult const& res,
                                 std::vector<anab::T0>& t0Col,
                                 art::Assns<recob::PFParticle, anab::T0>& pfpT0Assn,
                                 art::Assns<anab::T0, recob::OpFlash>& t0FlashAssn) const
{
  if (!res.matched) return;

  std::vector<art::Ptr<recob::PFParticle>> pfps;
  art::Handle<std::vector<recob::PFParticle>> pfpHandle;
  if (evt.getByLabel(fPFParticleModuleLabel, pfpHandle)) {
    for (size_t iPfp = 0; iPfp < pfpHandle->size(); ++iPfp) {
      if (!fSelectPrimaryOnly || (*pfpHandle)[iPfp].IsPrimary()) pfps.emplace_back(pfpHandle, iPfp);
    }
  }
  if (pfps.empty() && !fMatchWithoutPFParticle) return;

  t0Col.push_back(MakeT0(res, 0));
  art::Ptr<anab::T0> t0Ptr = art::PtrMaker<anab::T0>{evt}(0);
  t0FlashAssn.addSingle(t0Ptr, art::Ptr<recob::OpFlash>(flashHandle, res.flash_idx));
  for (auto const& pfp : pfps) {
    pfpT0Assn.addSingle(pfp, t0Ptr);
  }

  mf::LogDebug("FlashMatchBDT") << "Matched OpFlash #" << res.flash_idx << " (T0 = " << t0Col.back().Time()
                                << " ns, BDT = " << res.bdt_score << ", PE = " << res.pe << ") to "
                                << pfps.size() << " PFParticle(s)";
}

} // namespace flashmatch

DEFINE_ART_MODULE(flashmatch::FlashMatchBDT)
