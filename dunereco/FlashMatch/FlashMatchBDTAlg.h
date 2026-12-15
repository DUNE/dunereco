#ifndef DUNERECO_FLASHMATCH_FLASHMATCHBDTALG_H
#define DUNERECO_FLASHMATCH_FLASHMATCHBDTALG_H

/**
 * \file FlashMatchBDTAlg.h
 *
 * \brief Pure C++ algorithmic engine for BDT-based charge-light matching in DUNE.
 *
 * Scores candidate flashes with an XGBoost BDT loaded from an external compact
 * binary asset and selects the highest-scoring one. The model file holds the names
 * of its inputs, in model order, and the parameters that define them (PEThreshold,
 * MinChannels, SpatialSigma, WideMinChannels; see scripts/export_bin_bdt.py), so a
 * model always runs with the inputs it was trained with. The available features
 * are listed in FlashMatchBDTAlg.cxx. They come from:
 *  - the recob::OpFlash (PE, centre, widths),
 *  - the OpHits of the flash (channel counts, PE sharing, hit-based widths, duration),
 *  - the set of candidates of the event (PE ranks, number of candidates),
 *  - a charge position (offsets between flash centre and vertex or charge centroid).
 * The detector-specific choices are thus the model file and a few options.
 *
 * \author Pierre Granger (pierre.granger@cern.ch)
 * \date 2026
 */

#include <vector>
#include <string>
#include <cmath>
#include <algorithm>
#include <cstddef>
#include <functional>
#include <limits>
#include <optional>
#include <utility>

#include "fhiclcpp/ParameterSet.h"
#include "lardataobj/RecoBase/OpFlash.h"
#include "lardataobj/RecoBase/PFParticle.h"
#include "lardataobj/RecoBase/SpacePoint.h"
#include "lardataobj/RecoBase/Vertex.h"
#include "BDTModel.h"

namespace flashmatch {

/// Location of a photon detector: on a TPC cathode, or elsewhere below or above the detector centre in y
enum class PDRegion { Cathode, NegY, PosY };

/// One OpHit of a flash, at the centre of its photon detector
struct FlashHit {
  double pe = 0.;
  double time = 0.;              ///< PeakTime [us]
  double y = 0., z = 0.;         ///< PD centre [cm]
  int channel = -1;
  PDRegion region = PDRegion::NegY;
};

/// Feature values for candidates outside a PE ranking, and floor of the PE ratio.
/// They are part of the trained models: changing them requires retraining.
constexpr double kNotRanked = 999.;
constexpr double kMinPERatio = 1e-6;
constexpr double kMinLog10PERatio = -6.;   ///< log10(kMinPERatio)

/// Observables of a candidate flash; hit-based ones are only filled when hits are given
struct Candidate {
  int flash_idx = -1;        ///< Index in the OpFlash collection
  double time = 0.;          ///< OpFlash time [us]
  double pe = 0., y = 0., z = 0., y_width = 0., z_width = 0.;   ///< from the OpFlash
  int n_channels = 0, n_hits = 0;
  double hit_y_width = 0., hit_z_width = 0., duration = 0.;
  double frac_cathode = 0., frac_membrane_neg_y = 0., frac_membrane_pos_y = 0.;
  double frac_top1_channel = 0., frac_top3_channels = 0.;
  double pe_rank = kNotRanked, log10_pe_ratio = kMinLog10PERatio;             ///< among all candidates
  double pe_rank_wide = kNotRanked, log10_pe_ratio_wide = kMinLog10PERatio;   ///< among candidates with >= WideMinChannels
};

struct MatchResult {
  bool matched = false;
  int flash_idx = -1;       ///< Index in original flash collection
  double flash_time = 0.0;  ///< Reconstructed flash time [us]
  double bdt_score = 0.0;   ///< BDT classification score in [0, 1]
  double pe = 0.0;          ///< Flash total PE
  double dy = 0.0;          ///< Centroid delta Y [cm]
  double dz = 0.0;          ///< Centroid delta Z [cm]
  double chi2 = 0.0;        ///< Spatial chi2
  int n_candidates = 0;     ///< Number of candidate flashes
};

class FlashMatchBDTAlg {
public:
  /// Options; the features and the parameters that define them come from the model file
  struct Config {
    std::string weight_file;          ///< Path or filename of the binary model
    double min_bdt_score = 0.;        ///< Minimum BDT score to declare a positive match
    bool fallback_to_charge = false;  ///< Charge features: SpacePoint centroid if no vertex
  };

  FlashMatchBDTAlg();
  explicit FlashMatchBDTAlg(const fhicl::ParameterSet& pset);
  explicit FlashMatchBDTAlg(const Config& config);

  void Configure(const fhicl::ParameterSet& pset);
  void Configure(const Config& config);

  /// Whether the features (or the candidate selection) need the OpHits of the flashes
  bool UsesHits() const { return fUsesHits; }
  /// Whether the features need a charge position; if not, the match is the same for every PFParticle
  bool UsesCharge() const { return fUsesCharge; }

  /// SpacePoints of the PFParticle at an index of the PFParticle collection
  using SpacePointsOf = std::function<std::vector<const recob::SpacePoint*>(size_t)>;

  /**
   * @brief Charge position (y, z) of a PFParticle, for the charge features [cm].
   *
   * Its vertex if valid. Otherwise, with FallbackToCharge, the centroid of the SpacePoints of the
   * PFParticle and all its descendants (Pandora attaches them to the daughters of the neutrino).
   *
   * @param pfps PFParticle collection
   * @param index Index of the PFParticle in pfps
   * @param vertex Its vertex, or nullptr
   * @param spacePoints SpacePoints of each PFParticle of pfps; only used for the fallback
   * @return (y, z), or nothing if neither is available
   */
  std::optional<std::pair<double, double>> ChargePosition(const std::vector<recob::PFParticle>& pfps,
                                                          size_t index,
                                                          const recob::Vertex* vertex,
                                                          const SpacePointsOf& spacePoints) const;

  /**
   * @brief Candidate flashes (>= PEThreshold PE and >= MinChannels channels) and their observables.
   *
   * @param flashes Input collection of recob::OpFlash
   * @param hits hits[i] are the OpHits of flashes[i]; required if UsesHits()
   */
  std::vector<Candidate> SelectCandidates(const std::vector<recob::OpFlash>& flashes,
                                          const std::vector<std::vector<FlashHit>>* hits = nullptr) const;

  /**
   * @brief Select the highest-scoring candidate for a charge position.
   *
   * @param candidates Output of SelectCandidates
   * @param charge_y Y coordinate of reconstructed vertex or centroid [cm]
   * @param charge_z Z coordinate of reconstructed vertex or centroid [cm]
   * @param has_charge Whether the charge position is valid (required if UsesCharge())
   * @return MatchResult Output matching summary and best flash index
   */
  MatchResult Match(const std::vector<Candidate>& candidates,
                    double charge_y,
                    double charge_z,
                    bool has_charge = true) const;

  /// SelectCandidates + Match
  MatchResult Match(const std::vector<recob::OpFlash>& flashes,
                    double charge_y,
                    double charge_z,
                    bool has_charge = true,
                    const std::vector<std::vector<FlashHit>>* hits = nullptr) const;

  const Config& GetConfig() const { return fConfig; }
  const BDTModel& GetModel() const { return fModel; }

  /// Inputs of one feature evaluation
  struct FeatureInput {
    const Candidate& c;
    double dy, dz, sigma;
    int n_candidates;
  };
  using FeatureFn = double (*)(const FeatureInput&);

private:
  void Setup();

  Config fConfig;
  BDTModel fModel;
  std::vector<FeatureFn> fFeatures;   ///< resolved features of the model
  bool fUsesHits = false;
  bool fUsesCharge = false;
  bool fUsesWideRank = false;         ///< pe_rank_wide or log10_pe_ratio_wide
  // Parameters of the model file
  double fPEThreshold = 0.;
  int fMinChannels = 0;
  double fSpatialSigma = std::numeric_limits<double>::quiet_NaN();
  int fWideMinChannels = 0;
};

} // namespace flashmatch

#endif // DUNERECO_FLASHMATCH_FLASHMATCHBDTALG_H
