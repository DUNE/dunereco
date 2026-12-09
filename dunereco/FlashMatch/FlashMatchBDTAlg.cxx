/**
 * \file FlashMatchBDTAlg.cxx
 *
 * \brief Pure C++ algorithmic engine for BDT-based charge-light matching in DUNE.
 *
 * \author Pierre Granger (pierre.granger@cern.ch)
 * \date 2026
 */

#include "FlashMatchBDTAlg.h"
#include "cetlib_except/exception.h"
#include <functional>
#include <map>
#include <numeric>
#include <limits>
#include <cmath>

namespace flashmatch {

namespace {

  enum class Source { Flash, Hits, Event, Charge };

  struct FeatureDef {
    Source source;
    FlashMatchBDTAlg::FeatureFn value;
  };

  using In = FlashMatchBDTAlg::FeatureInput;

  /// Available model inputs. A model file lists the ones it was trained with, in its order.
  const std::map<std::string, FeatureDef>& FeatureTable()
  {
    static const std::map<std::string, FeatureDef> table = {
      // recob::OpFlash
      {"log10_pe",            {Source::Flash, [](In const& i) { return std::log10(std::max(i.c.pe, 1.0)); }}},
      {"y",                   {Source::Flash, [](In const& i) { return i.c.y; }}},
      {"z",                   {Source::Flash, [](In const& i) { return i.c.z; }}},
      {"y_width",             {Source::Flash, [](In const& i) { return i.c.y_width; }}},
      {"z_width",             {Source::Flash, [](In const& i) { return i.c.z_width; }}},
      {"width_sum",           {Source::Flash, [](In const& i) { return i.c.y_width + i.c.z_width; }}},
      // OpHits of the flash (at the centre of their PD)
      {"n_channels",          {Source::Hits, [](In const& i) { return double(i.c.n_channels); }}},
      {"n_hits",              {Source::Hits, [](In const& i) { return double(i.c.n_hits); }}},
      {"hit_y_width",         {Source::Hits, [](In const& i) { return i.c.hit_y_width; }}},
      {"hit_z_width",         {Source::Hits, [](In const& i) { return i.c.hit_z_width; }}},
      {"frac_cathode",        {Source::Hits, [](In const& i) { return i.c.frac_cathode; }}},
      {"frac_membrane_neg_y", {Source::Hits, [](In const& i) { return i.c.frac_membrane_neg_y; }}},
      {"frac_membrane_pos_y", {Source::Hits, [](In const& i) { return i.c.frac_membrane_pos_y; }}},
      {"frac_top1_channel",   {Source::Hits, [](In const& i) { return i.c.frac_top1_channel; }}},
      {"frac_top3_channels",  {Source::Hits, [](In const& i) { return i.c.frac_top3_channels; }}},
      {"duration",            {Source::Hits, [](In const& i) { return i.c.duration; }}},
      // candidates of the event
      {"pe_rank",             {Source::Event, [](In const& i) { return i.c.pe_rank; }}},
      {"log10_pe_ratio",      {Source::Event, [](In const& i) { return i.c.log10_pe_ratio; }}},
      {"pe_rank_wide",        {Source::Hits, [](In const& i) { return i.c.pe_rank_wide; }}},
      {"log10_pe_ratio_wide", {Source::Hits, [](In const& i) { return i.c.log10_pe_ratio_wide; }}},
      {"n_candidates",        {Source::Event, [](In const& i) { return double(i.n_candidates); }}},
      // charge position (vertex or charge centroid)
      {"dy",                  {Source::Charge, [](In const& i) { return i.dy; }}},
      {"dz",                  {Source::Charge, [](In const& i) { return i.dz; }}},
      {"abs_dy",              {Source::Charge, [](In const& i) { return std::abs(i.dy); }}},
      {"abs_dz",              {Source::Charge, [](In const& i) { return std::abs(i.dz); }}},
      {"chi2",                {Source::Charge, [](In const& i) {
                                 const double a = i.dy / i.sigma, b = i.dz / i.sigma;
                                 return a * a + b * b; }}},
      {"chi",                 {Source::Charge, [](In const& i) {
                                 const double a = i.dy / i.sigma, b = i.dz / i.sigma;
                                 return std::sqrt(a * a + b * b); }}},
    };
    return table;
  }

  /// Hit-based observables of a flash
  void SummariseHits(std::vector<FlashHit> hits, Candidate& c)
  {
    c.n_hits = static_cast<int>(hits.size());
    if (hits.empty()) return;
    std::stable_sort(hits.begin(), hits.end(), [](FlashHit const& a, FlashHit const& b) { return a.time < b.time; });
    double pe = 0., sy = 0., sz = 0., cath = 0., memL = 0., memR = 0.;
    std::map<int, double> chpe;
    for (auto const& h : hits) {
      pe += h.pe;
      sy += h.pe * h.y;
      sz += h.pe * h.z;
      if (h.region == PDRegion::Cathode) cath += h.pe;
      else if (h.region == PDRegion::NegY) memL += h.pe;
      else memR += h.pe;
      chpe[h.channel] += h.pe;
    }
    c.n_channels = static_cast<int>(chpe.size());
    c.duration = hits.back().time - hits.front().time;
    // Without PE, the PE-weighted widths and fractions stay 0 (not expected in practice)
    if (pe <= 0.) return;
    const double my = sy / pe, mz = sz / pe;
    double vy = 0., vz = 0.;
    for (auto const& h : hits) {
      vy += h.pe * (h.y - my) * (h.y - my);
      vz += h.pe * (h.z - mz) * (h.z - mz);
    }
    c.hit_y_width = std::sqrt(vy / pe);
    c.hit_z_width = std::sqrt(vz / pe);
    c.frac_cathode = cath / pe;
    c.frac_membrane_neg_y = memL / pe;
    c.frac_membrane_pos_y = memR / pe;
    std::vector<double> top;
    for (auto const& ch : chpe) top.push_back(ch.second);
    std::sort(top.begin(), top.end(), std::greater<>());
    c.frac_top1_channel = top[0] / pe;
    c.frac_top3_channels = (top[0] + (top.size() > 1 ? top[1] : 0.) + (top.size() > 2 ? top[2] : 0.)) / pe;
  }

  /// PE rank (0 = brightest) and log10(PE / brightest) among the selected candidates
  void Rank(std::vector<Candidate>& cands, std::vector<bool> const& sel,
            double Candidate::*rank, double Candidate::*ratio)
  {
    std::vector<size_t> order;
    for (size_t i = 0; i < cands.size(); ++i)
      if (sel[i]) order.push_back(i);
    if (order.empty()) return;
    std::stable_sort(order.begin(), order.end(), [&cands](size_t a, size_t b) { return cands[a].pe > cands[b].pe; });
    const double pe_max = std::max(cands[order[0]].pe, 1.0);
    for (size_t r = 0; r < order.size(); ++r) {
      Candidate& c = cands[order[r]];
      c.*rank = static_cast<double>(r);
      c.*ratio = std::log10(std::max(c.pe / pe_max, kMinPERatio));
    }
  }

} // namespace

FlashMatchBDTAlg::FlashMatchBDTAlg()
  : fConfig{}
{}

FlashMatchBDTAlg::FlashMatchBDTAlg(const fhicl::ParameterSet& pset)
{
  Configure(pset);
}

FlashMatchBDTAlg::FlashMatchBDTAlg(const Config& config)
  : fConfig(config)
{
  Configure(config);
}

void FlashMatchBDTAlg::Configure(const fhicl::ParameterSet& pset)
{
  for (auto const& key : {"Features", "PEThreshold", "MinChannels", "SpatialSigma", "WideMinChannels"}) {
    if (pset.has_key(key)) {
      throw cet::exception("FlashMatchBDTAlg") << key << " is not a configuration parameter: it is set by the model file"
                                               << " (see scripts/export_bin_bdt.py)\n";
    }
  }
  if (pset.has_key("CathodeX")) {
    throw cet::exception("FlashMatchBDTAlg") << "CathodeX is not a configuration parameter: the cathode is taken from the geometry\n";
  }
  fConfig = Config{};
  fConfig.weight_file = pset.get<std::string>("WeightFile");
  fConfig.min_bdt_score = pset.get<double>("MinBDTScore");
  Setup();
  // Only applies to models with charge features, for which it is required
  if (fUsesCharge) fConfig.fallback_to_charge = pset.get<bool>("FallbackToCharge");
}

void FlashMatchBDTAlg::Configure(const Config& config)
{
  fConfig = config;
  Setup();
}

void FlashMatchBDTAlg::Setup()
{
  if (!fModel.Load(fConfig.weight_file)) {
    throw cet::exception("FlashMatchBDTAlg") << "Cannot load the BDT model \"" << fConfig.weight_file
                                             << "\" (searched as given, then in FW_SEARCH_PATH and FHICL_FILE_PATH)\n";
  }

  // Features of the model
  fFeatures.clear();
  fUsesHits = false;
  fUsesCharge = false;
  fUsesWideRank = false;
  for (auto const& name : fModel.FeatureNames()) {
    auto const it = FeatureTable().find(name);
    if (it == FeatureTable().end()) {
      cet::exception e("FlashMatchBDTAlg");
      e << "Unknown feature \"" << name << "\" in " << fConfig.weight_file << ". Available:";
      for (auto const& f : FeatureTable()) e << " " << f.first;
      throw e << "\n";
    }
    fFeatures.push_back(it->second.value);
    fUsesHits |= it->second.source == Source::Hits;
    fUsesCharge |= it->second.source == Source::Charge;
    fUsesWideRank |= name == "pe_rank_wide" || name == "log10_pe_ratio_wide";
  }

  // Parameters of the model: those its features need are required, unknown ones refused
  std::map<std::string, double> params = fModel.Parameters();
  auto take = [&params, this](std::string const& name, bool required) {
    auto const it = params.find(name);
    if (it == params.end()) {
      if (required) {
        throw cet::exception("FlashMatchBDTAlg") << fConfig.weight_file << " has no parameter " << name << "\n";
      }
      return std::numeric_limits<double>::quiet_NaN();
    }
    const double value = it->second;
    params.erase(it);
    return value;
  };
  fPEThreshold = take("PEThreshold", true);
  fMinChannels = static_cast<int>(take("MinChannels", true));
  fSpatialSigma = take("SpatialSigma", fUsesCharge);
  const double wide_min_channels = take("WideMinChannels", fUsesWideRank);
  fWideMinChannels = fUsesWideRank ? static_cast<int>(wide_min_channels) : 0;
  if (!params.empty()) {
    throw cet::exception("FlashMatchBDTAlg") << fConfig.weight_file << " has an unknown parameter "
                                             << params.begin()->first << "\n";
  }
  fUsesHits |= fMinChannels > 0;
}

std::optional<std::pair<double, double>> FlashMatchBDTAlg::ChargePosition(const std::vector<recob::PFParticle>& pfps,
                                                                          size_t index,
                                                                          const recob::Vertex* vertex,
                                                                          const SpacePointsOf& spacePoints) const
{
  if (vertex && vertex->isValid()) return std::make_pair(vertex->position().Y(), vertex->position().Z());
  if (!fConfig.fallback_to_charge || !spacePoints) return std::nullopt;

  // SpacePoint centroid over the hierarchy of the PFParticle
  std::map<size_t, size_t> selfToIndex;   // PFParticle::Self() -> index
  for (size_t i = 0; i < pfps.size(); ++i) {
    selfToIndex[pfps[i].Self()] = i;
  }
  double sum_y = 0.0;
  double sum_z = 0.0;
  size_t count = 0;
  std::vector<bool> visited(pfps.size(), false);
  std::vector<size_t> stack{index};
  while (!stack.empty()) {
    const size_t j = stack.back();
    stack.pop_back();
    if (visited[j]) continue;
    visited[j] = true;
    for (const recob::SpacePoint* sp : spacePoints(j)) {
      if (sp) {
        sum_y += sp->XYZ()[1];
        sum_z += sp->XYZ()[2];
        ++count;
      }
    }
    for (const size_t d : pfps[j].Daughters()) {
      const auto it = selfToIndex.find(d);
      if (it != selfToIndex.end()) stack.push_back(it->second);
    }
  }
  if (count == 0) return std::nullopt;
  return std::make_pair(sum_y / static_cast<double>(count), sum_z / static_cast<double>(count));
}

std::vector<Candidate> FlashMatchBDTAlg::SelectCandidates(const std::vector<recob::OpFlash>& flashes,
                                                          const std::vector<std::vector<FlashHit>>* hits) const
{
  if (fUsesHits && !(hits && hits->size() == flashes.size())) {
    throw cet::exception("FlashMatchBDTAlg") << "the configured features need the hits of every flash\n";
  }
  std::vector<Candidate> cands;
  for (size_t i = 0; i < flashes.size(); ++i) {
    const auto& f = flashes[i];
    if (f.TotalPE() < fPEThreshold) continue;
    Candidate c;
    c.flash_idx = static_cast<int>(i);
    c.time = f.Time();
    c.pe = f.TotalPE();
    c.y = f.YCenter();
    c.z = f.ZCenter();
    c.y_width = f.YWidth();
    c.z_width = f.ZWidth();
    if (fUsesHits) SummariseHits((*hits)[i], c);
    if (c.n_channels < fMinChannels) continue;
    cands.push_back(c);
  }
  Rank(cands, std::vector<bool>(cands.size(), true), &Candidate::pe_rank, &Candidate::log10_pe_ratio);
  if (fUsesWideRank) {
    std::vector<bool> wide(cands.size());
    for (size_t i = 0; i < cands.size(); ++i) wide[i] = cands[i].n_channels >= fWideMinChannels;
    Rank(cands, wide, &Candidate::pe_rank_wide, &Candidate::log10_pe_ratio_wide);
  }
  return cands;
}

MatchResult FlashMatchBDTAlg::Match(const std::vector<recob::OpFlash>& flashes,
                                    double charge_y,
                                    double charge_z,
                                    bool has_charge,
                                    const std::vector<std::vector<FlashHit>>* hits) const
{
  return Match(SelectCandidates(flashes, hits), charge_y, charge_z, has_charge);
}

MatchResult FlashMatchBDTAlg::Match(const std::vector<Candidate>& candidates,
                                    double charge_y,
                                    double charge_z,
                                    bool has_charge) const
{
  MatchResult result;

  if (!fModel.IsLoaded()) return result;
  if (fUsesCharge && (!has_charge || !std::isfinite(charge_y) || !std::isfinite(charge_z))) return result;

  const int n_cand = static_cast<int>(candidates.size());
  result.n_candidates = n_cand;

  float best_score = -1.0f;
  int best = -1;
  std::vector<float> x(fFeatures.size());
  for (int k = 0; k < n_cand; ++k) {
    const Candidate& c = candidates[k];
    const In in{c, fUsesCharge ? c.y - charge_y : 0., fUsesCharge ? c.z - charge_z : 0., fSpatialSigma, n_cand};
    for (size_t j = 0; j < fFeatures.size(); ++j) {
      x[j] = static_cast<float>(fFeatures[j](in));
      if (!std::isfinite(x[j])) x[j] = 0.0f;   // mimics np.nan_to_num
    }
    const float score = fModel.PredictProba(x.data());
    if (score > best_score) {
      best_score = score;
      best = k;
    }
  }

  if (best >= 0) {
    const Candidate& c = candidates[best];
    result.flash_idx = c.flash_idx;
    result.flash_time = c.time;
    result.bdt_score = static_cast<double>(best_score);
    result.pe = c.pe;
    if (fUsesCharge) {
      result.dy = c.y - charge_y;
      result.dz = c.z - charge_z;
      const double a = result.dy / fSpatialSigma, b = result.dz / fSpatialSigma;
      result.chi2 = a * a + b * b;
    }
    result.matched = best_score >= fConfig.min_bdt_score;
  }

  return result;
}

} // namespace flashmatch
