/////////////////////////////////////////////////////////////////////////////////////
// Class:        LowEEvent                                                         //
// Module Type:  producer                                                          //
// Module Label: solarevent                                                        //
// File:         LowEEvent_module.cc                                               //
//                                                                                 //
// Event producer for LowE analysis. It collects information about                 //
// particles, blips/clusters/pandora and flashes.                                  //
//                                                                                 //
// Can be used as template for other LowEEvent producers (radiological, supernova) //
/////////////////////////////////////////////////////////////////////////////////////

#ifndef SolarEvent_H
#define SolarEvent_H 1

#include "dunereco/LowEUtils/LowEEvent.h"
#include "dunereco/LowEUtils/LikelihoodComputer.h"

#include "art/Framework/Principal/Run.h"
#include "larcore/Geometry/Geometry.h"
#include "canvas/Persistency/Provenance/ProcessHistory.h"
#include "fhiclcpp/ParameterSetRegistry.h"
#include "dunereco/LowEUtils/LowEUtils.h"

using namespace solar;
using namespace producer;

namespace lowe
{
    class SolarEvent : public art::EDProducer
    {
    public:
        explicit SolarEvent(const fhicl::ParameterSet &);
        virtual ~SolarEvent();
    
        void beginJob();
        void beginRun(art::Run &run) override;
        void endJob();
        void reconfigure(fhicl::ParameterSet const &p);

        // The producer routine, called once per event.
        void produce(art::Event &);

    private:
        // Simulation parameter read from the configuration history stored in the input file.
        double GetSimulationParameter(art::Run const &run, std::string const &key) const;

        // The parameters we'll read from the .fcl file.
        std::string fSignalLabel;   // Input tag for MCTruth label
        std::string fGEANTLabel;    // Input tag for GEANT label
        std::string fClusterLabel;  // Input tag for LowECluster collection
        std::string fOpFlashLabel;  // Input tag for OpFlash collection
        std::string fFlashMatchBy;  // Flash-matching algorithm ("maximum", "light_map" or "maximumlikelihood")
        std::string fLikelihoodInputDir; // Directory with the MLL input files (required for "maximumlikelihood")
        double fTrendThreshold;     // Transition value [PE] to the extrapolated PDF parameters in the MLL
        double fChargeToEnergy;     // Charge-to-energy factor [MeV/(ADC*tick)] of the MLL energy estimate
        LikelihoodComputer fLikelihoodComputer; // Likelihood computer for flash matching
        bool fLikelihoodComputerSet = false;    // True once fLikelihoodComputer has been built
        bool fDebug;
        lowe::LowEUtils *lowe;
        producer::ProducerUtils *producer;
    };
    } // namespace lowe

//------------------------------------------------------------------------------

namespace lowe
{
    DEFINE_ART_MODULE(SolarEvent)
}

#endif // SolarEvent_H

//------------------------------------------------------------------------------

namespace lowe
{
    //--------------------------------------------------------------------------
    // Constructor
    SolarEvent::SolarEvent(fhicl::ParameterSet const &p)
        : EDProducer{p},
        fSignalLabel(p.get<std::string>("SignalLabel", "marley")),
        fGEANTLabel(p.get<std::string>("GEANTLabel", "largeant")),
        fClusterLabel(p.get<std::string>("ClusterLabel", "solarcluster")),
        fOpFlashLabel(p.get<std::string>("OpFlashLabel", "solarflash")),
        fFlashMatchBy(p.get<std::string>("FlashMatchBy", "maximum")),
        fLikelihoodInputDir(""),
        fTrendThreshold(p.get<double>("TrendThreshold", 20.0)),
        fChargeToEnergy(p.get<double>("ChargeToEnergy", 8.8e-3)),
        fDebug(p.get<bool>("Debug", false)),
        lowe(new lowe::LowEUtils(p)),
        producer(new producer::ProducerUtils(p))
    {
        reconfigure(p);
        produces<std::vector<lowe::LowEEvent>>();
        produces<art::Assns<lowe::LowEEvent, solar::LowECluster>>("LowEClusterAssns");
        produces<art::Assns<lowe::LowEEvent, recob::OpFlash>>("LowEFlashAssns");

        if (fFlashMatchBy == "maximumlikelihood") {
            // Required only by the maximum-likelihood flash matching: no default on purpose.
            fLikelihoodInputDir = p.get<std::string>("LikelihoodInputDir");
        }
    }

    //--------------------------------------------------------------------------
    double SolarEvent::GetSimulationParameter(art::Run const &run, std::string const &key) const
    {
        // Look for the value in the latest process that has it in its configuration
        auto const &history = run.processHistory();
        for (auto it = history.rbegin(); it != history.rend(); ++it) {
            fhicl::ParameterSet pset;
            if (!fhicl::ParameterSetRegistry::get(it->parameterSetID(), pset)) continue;
            double value = 0.;
            if (pset.get_if_present<double>(key, value)) {
                mf::LogInfo("SolarEvent") << "Using " << key << " = " << value << " from process " << it->processName();
                return value;
            }
        }
        throw cet::exception("SolarEvent") << key << " not found in the configuration history of the input file.\n";
    }

    //--------------------------------------------------------------------------
    void SolarEvent::beginRun(art::Run &run)
    {
        if (fFlashMatchBy != "maximumlikelihood" || fLikelihoodComputerSet) return;

        art::ServiceHandle<geo::Geometry> geom;
        std::string geoName = geom->DetectorName();
        std::string geom_identifier;
        if (geoName.find("dune10kt") != std::string::npos) {
          geom_identifier = "dune10kt";
        }
        else if(geoName.find("dunevd10kt") != std::string::npos) {
          geom_identifier = "dunevd10kt";
        }
        else {
          throw cet::exception("SolarEvent") << "Geometry " << geoName << " not supported. Only dune10kt and dunevd10kt are supported.\n";
        }
        const double scintYield = GetSimulationParameter(run, "services.LArPropertiesService.ElectronScintYield"); // [photons/MeV]
        const double pde = GetSimulationParameter(run, "services.OpDetResponseInterface.QuantumEfficiency");
        const double driftVelocity = art::ServiceHandle<detinfo::DetectorPropertiesService const>()->DataForJob().DriftVelocity(); // [cm/us]
        const double electronLifetime = art::ServiceHandle<detinfo::DetectorPropertiesService const>()->DataForJob().ElectronLifetime(); // [us]
        lowe->SetLikelihoodComputer(scintYield, pde, geom_identifier, fLikelihoodComputer, fLikelihoodInputDir, fTrendThreshold, driftVelocity, electronLifetime, fChargeToEnergy);
        fLikelihoodComputerSet = true;
    }

    //--------------------------------------------------------------------------
    void SolarEvent::reconfigure(fhicl::ParameterSet const &p)
    {
        // Reconfigure the parameters from the FHiCL file
    }

    //--------------------------------------------------------------------------
    // Destructor
    SolarEvent::~SolarEvent()
    {
        delete producer;
    }
    
    //--------------------------------------------------------------------------
    void SolarEvent::beginJob()
    {
        // Initialization code if needed
    }
    
    //--------------------------------------------------------------------------
    void SolarEvent::endJob()
    {
        // Cleanup code if needed
    }
    
    //--------------------------------------------------------------------------
    void SolarEvent::produce(art::Event &evt)
    {
        std::string sSolarEvent = "SolarEvent::produce called\n";
        std::string sSolarEventFinding = "";
        std::string sSolarEventErrors = "";
        // Initialize the backtracking variables
        std::vector<std::set<int>> trackids = {};
        std::map<int, simb::MCParticle> ThisGeneratorParts;
        // Initialize the objects for LowEUtils and ProducerUtils instances
        std::vector<bool> EventCandidateFound = {}; // Vector to store if a cluster is a candidate for an event
        std::vector<std::vector<int>> EventCandidateIdx = {}; // Indices of Main and Adjacent clusters
        std::vector<std::vector<art::Ptr<solar::LowECluster>>> EventCandidateVector = {}; // Main and Adjacent clusters
        auto const clockData = art::ServiceHandle<detinfo::DetectorClocksService>()->DataFor(evt);
        // Prepare the output data: a vector of LowEEvents and associations to LowEClusters and OpFlashes
        std::unique_ptr<std::vector<lowe::LowEEvent>> SolarEventPtr(new std::vector<lowe::LowEEvent>);
        std::unique_ptr<art::Assns<lowe::LowEEvent, solar::LowECluster>> ClusterAssnPtr(new art::Assns<lowe::LowEEvent, solar::LowECluster>);
        std::unique_ptr<art::Assns<lowe::LowEEvent, recob::OpFlash>> FlashAssnPtr(new art::Assns<lowe::LowEEvent, recob::OpFlash>);
        // Get input data: LowEClusters and OpFlashes (need to implement blips/clusters/pandora handling)
        std::vector<art::Ptr<solar::LowECluster>> ClusterPtr;
        std::vector<art::Ptr<recob::OpFlash>> FlashPtr;

        // Get MCTruth information
        auto SignalHandle = evt.getValidHandle<std::vector<simb::MCTruth>>(fSignalLabel); // Get generator handle
        std::string SolarTruthInfo = "SolarEvent::produce: MCTruth information for label " + fSignalLabel;
        art::FindManyP<simb::MCParticle> Assn(SignalHandle, evt, fGEANTLabel);            // Assign labels to MCPArticles
        producer->FillMyMaps(ThisGeneratorParts, Assn, SignalHandle);                  // Fill empty list with previously assigned particles
        SolarTruthInfo = SolarTruthInfo + "\n# of particles " + ProducerUtils::str(int(ThisGeneratorParts.size())) + " for " + fSignalLabel;

        const simb::MCNeutrino &nue = SignalHandle->at(0).GetNeutrino();
        SolarTruthInfo = SolarTruthInfo + "\n\tNeutrino Energy: " + ProducerUtils::str(1e3*nue.Nu().E()) + " MeV with vertex (x,y,z) " + ProducerUtils::str(nue.Nu().Vx()) + ", " + ProducerUtils::str(nue.Nu().Vy()) + ", " + ProducerUtils::str(nue.Nu().Vz());

        float eKE = 0;
        float eVertex[3] = {-1e6, -1e6, -1e6}; // Initialize electron vertex to invalid values
        if (ThisGeneratorParts.size() > 0) {
            std::string ElectronTruthInfo;
            for (std::map<int, simb::MCParticle>::iterator iter = ThisGeneratorParts.begin(); iter != ThisGeneratorParts.end(); iter++)
            {
                std::set<int> ThisGeneratorIDs = {};
                trackids.push_back(ThisGeneratorIDs);
                trackids[0].insert(iter->first);
                int pdg = iter->second.PdgCode();

                if (pdg == 11 && 1e3*iter->second.E()-1e3*iter->second.Mass() > eKE) {
                    eKE = 1e3*iter->second.E()-1e3*iter->second.Mass();
                    eVertex[0] = iter->second.EndX();
                    eVertex[1] = iter->second.EndY();
                    eVertex[2] = iter->second.EndZ();
                    ElectronTruthInfo = "\n\tMain e⁻ Energy: " + ProducerUtils::str(eKE) + "MeV with vertex (x,y,z) " + ProducerUtils::str(eVertex[0]) + ", " + ProducerUtils::str(eVertex[1]) + ", " + ProducerUtils::str(eVertex[2]);
                }
            }

            if (eKE > 0) {
                SolarTruthInfo = SolarTruthInfo + ElectronTruthInfo;
            }
        }

        else {
            std::set<int> ThisGeneratorIDs = {};
            trackids.push_back(ThisGeneratorIDs);
        }

        producer->PrintInColor(SolarTruthInfo, producer::ProducerUtils::GetColor("magenta"));

        auto ClusterHandle = evt.getValidHandle<std::vector<solar::LowECluster>>(fClusterLabel); // Get LowECluster handle
        auto FlashHandle = evt.getValidHandle<std::vector<recob::OpFlash>>(fOpFlashLabel); // Get OpFlash handle
        for (const auto &cluster : *ClusterHandle) {
            ClusterPtr.push_back(art::Ptr<solar::LowECluster>(ClusterHandle, &cluster - &(*ClusterHandle)[0]));
        }
        for (const auto &flash : *FlashHandle) {
            FlashPtr.push_back(art::Ptr<recob::OpFlash>(FlashHandle, &flash - &(*FlashHandle)[0]));
        }

        // Process the clusters to generate groups of Main and Adjacent clusters
        lowe->FindPrimaryClusters(ClusterPtr, EventCandidateFound, EventCandidateVector, EventCandidateIdx, clockData, evt);
        
        if (EventCandidateVector.empty()) {
            sSolarEventErrors += "No event candidates found.\n";
        }

        sSolarEventFinding += "Found " + ProducerUtils::str(EventCandidateVector.size()) + " event candidates.\n";

        auto const detProp = art::ServiceHandle<detinfo::DetectorPropertiesService const>()->DataFor(evt, clockData);
        fLikelihoodComputer.SetDriftVelocity(float(detProp.DriftVelocity()));

        // Fill the LowEEvent object with the found clusters
        for (size_t i = 0; i < EventCandidateVector.size(); ++i)
        {
            sSolarEventFinding += "Processing event candidate " + ProducerUtils::str(i) + " with " + ProducerUtils::str(EventCandidateVector[i].size()) + " clusters.\n";
            lowe::LowEEvent event;                 
            event.setClustersIdx(EventCandidateIdx[i]); // Set the indices of the clusters in the event
            event.setPtrClusters(EventCandidateVector[i]); // Set the clusters from the vector of Ptr<solar::LowECluster>
            event.setPtrFlashes(FlashPtr); // Set the flashes from the vector of Ptr<recob::OpFlash>

            int matchedFlashIndex = -1;

            if (!FlashPtr.empty()) {
                if (fFlashMatchBy == "maximumlikelihood") {
                    matchedFlashIndex = lowe->MatchPDSFlashMLL(EventCandidateVector[i], FlashPtr, clockData, evt, fLikelihoodComputer, fDebug);
                }
                else { // "maximum" or "light_map", handled inside MatchPDSFlash
                    matchedFlashIndex = lowe->MatchPDSFlash(EventCandidateVector[i], FlashPtr, clockData, evt, fDebug);
                }

                if (matchedFlashIndex >= 0) {
                    art::Ptr<recob::OpFlash> matchedFlashPtr = FlashPtr[matchedFlashIndex];
                    event.setPtrMatchedFlash(matchedFlashPtr); // Set the matched flash from a Ptr<recob::OpFlash>
                    sSolarEventFinding += "Matched flash index: " + ProducerUtils::str(matchedFlashIndex) + "\n";
                }

                else {
                    sSolarEventFinding += "No flash candidate matched to the cluster.\n";
                }
            }

            else {
                sSolarEventFinding += "No OpFlashes available for matching.\n";
            }

            // Check that method isMatchedFlashValid() returns true
            if (event.isMatchedFlashValid()) {
                sSolarEventFinding += "Matched flash is valid.\n";
            }

            else {
                sSolarEventErrors += "Matched flash is not valid.\n";
            }

            // Add the event to the SolarEventPtr vector
            SolarEventPtr->push_back(event);
        }
        
        // Create associations between LowEEvents and LowEClusters
        for (size_t i = 0; i < SolarEventPtr->size(); ++i)
        {
            const auto &event = SolarEventPtr->at(i);
            std::vector<art::Ptr<solar::LowECluster>> clusterPtr = {};
            for (const auto &clusterIdx : event.getClustersIdx())
            {
                if (clusterIdx < int(ClusterPtr.size())) {
                    clusterPtr.push_back(ClusterPtr[clusterIdx]);
                }

                else {
                    // producer->PrintInColor("Cluster index out of bounds: " + ProducerUtils::str(clusterIdx), ProducerUtils::GetColor("red"), "Debug");
                    sSolarEventErrors += "Cluster index out of bounds: " + ProducerUtils::str(clusterIdx) + "\n";
                }
            }

            util::CreateAssn(*this, evt, *SolarEventPtr, clusterPtr, *(ClusterAssnPtr.get()), i);
            util::CreateAssn(*this, evt, *SolarEventPtr, FlashPtr, *(FlashAssnPtr.get()), i);
        }

        // Store the LowEEvents and associations in the event
        evt.put(std::move(SolarEventPtr));
        evt.put(std::move(ClusterAssnPtr), "LowEClusterAssns");
        evt.put(std::move(FlashAssnPtr), "LowEFlashAssns");

        // Print the debug information
        if (fDebug) {
            producer->PrintInColor(sSolarEvent, producer::ProducerUtils::GetColor("yellow"));
            producer->PrintInColor(sSolarEventFinding, producer::ProducerUtils::GetColor("green"), "Debug");
            producer->PrintInColor(sSolarEventErrors, producer::ProducerUtils::GetColor("red"), "Debug");
        }
    }
} // namespace lowe
