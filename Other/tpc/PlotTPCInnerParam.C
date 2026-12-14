// ---------------------------------------------------------
// Particle information
// ---------------------------------------------------------

struct Particle {
    int pid;
    std::string name;
    Color_t color;
};

// ---------------------------------------------------------
// Create logarithmic bin edges
// ---------------------------------------------------------

std::vector<double> MakeLogBins(int nbins,
                               double xmin,
                               double xmax)
{
    std::vector<double> edges(nbins + 1);

    const double logmin = std::log10(xmin);
    const double logmax = std::log10(xmax);

    for (int i = 0; i <= nbins; ++i) {
        edges[i] = std::pow(
            10.0,
            logmin + (logmax - logmin) * i / nbins
        );
    }

    return edges;
}

// ---------------------------------------------------------
// Main macro
// ---------------------------------------------------------

void PlotTPCInnerParam(
    const char* inputFile,
    const char* outputFile = "PlotTPCInnerParam.root")
{
    // Enable multithreading
    ROOT::EnableImplicitMT();

    gStyle->SetOptStat(0);

    // -----------------------------------------------------
    // Histogram configuration
    // -----------------------------------------------------

    const int nbins = 170;
    const double xmin = 0.04;
    const double xmax = 20.0;

    auto bins = MakeLogBins(nbins, xmin, xmax);

    // -----------------------------------------------------
    // Particle species
    // -----------------------------------------------------

    std::vector<Particle> particlesV0 = {
        {0, "Electron", kRed+1},
        {2, "Pion",     kBlue+1},
        {3, "Kaon",     kGreen+2},
        {4, "Proton",   kMagenta+1}
    };

    std::vector<Particle> particlesTOF = {
        {2, "Pion",     kBlue+1},
        {3, "Kaon",     kGreen+2},
        {4, "Proton",   kMagenta+1},
        {5, "Deuteron", kOrange+7},
        {6, "Triton",   kCyan+2}
    };

    // -----------------------------------------------------
    // Open input ROOT file
    // -----------------------------------------------------

    std::unique_ptr<TFile> file(
        TFile::Open(inputFile, "READ")
    );

    if (!file || file->IsZombie()) {
        std::cerr << "Cannot open input file: "
                  << inputFile << std::endl;
        return;
    }

    // -----------------------------------------------------
    // Create chains for the two trees
    // -----------------------------------------------------

    TChain chainV0("O2tpcskimv0tree");
    TChain chainTOF("O2tpctofskimtree");

    int nDF = 0;
    int nV0 = 0;
    int nTOF = 0;

    // -----------------------------------------------------
    // Loop over all DF directories
    // -----------------------------------------------------

    TIter next(file->GetListOfKeys());
    TKey* key = nullptr;

    while ((key = static_cast<TKey*>(next()))) {

        std::string dirName = key->GetName();

        // Only directories starting with DF
        if (dirName.rfind("DF", 0) != 0)
            continue;

        TDirectory* dir = file->GetDirectory(
            dirName.c_str()
        );

        if (!dir)
            continue;

        ++nDF;

        // V0 tree
        if (dir->GetListOfKeys()->FindObject(
                "O2tpcskimv0tree")) {

            std::string path =
                std::string(inputFile) + "/" +
                dirName + "/O2tpcskimv0tree";

            chainV0.Add(path.c_str());
            ++nV0;
        }

        // TOF tree
        if (dir->GetListOfKeys()->FindObject(
                "O2tpctofskimtree")) {

            std::string path =
                std::string(inputFile) + "/" +
                dirName + "/O2tpctofskimtree";

            chainTOF.Add(path.c_str());
            ++nTOF;
        }
    }

    std::cout << "Found " << nDF
              << " DF directories" << std::endl;

    std::cout << "V0 trees: " << nV0 << std::endl;
    std::cout << "TOF trees: " << nTOF << std::endl;

    // -----------------------------------------------------
    // Output ROOT file
    // -----------------------------------------------------

    TFile output(outputFile, "RECREATE");

    // -----------------------------------------------------
    // Function to process a chain
    // -----------------------------------------------------

    auto ProcessTree = [&](TChain& chain,
                           const std::string& treeLabel,
                           const std::vector<Particle>& particles)
    {
        if (chain.GetNtrees() == 0) {
            std::cout << "No trees found for "
                      << treeLabel << std::endl;
            return;
        }

        std::cout << "\nProcessing "
                  << treeLabel << std::endl;

        ROOT::RDataFrame df(chain);

        // Store lazy histogram results separately
        // for positive and negative particles

        std::map<int, ROOT::RDF::RResultPtr<TH1D>> histosPlus;
        std::map<int, ROOT::RDF::RResultPtr<TH1D>> histosMinus;

        // -------------------------------------------------
        // Book all histograms
        // -------------------------------------------------

        for (const auto& particle : particles) {

            std::string histName =
                "hTPCInnerParam_" +
                treeLabel + "_" +
                particle.name;

            std::string histTitle =
                particle.name + " (" + treeLabel +
                ");p_{TPC inner} (GeV/c);Counts";

            auto filtered = df.Filter(
                [pid = particle.pid](unsigned char index) {
                    return index == pid;
                },
                {"fPidIndex"}
            );

            // ---------------------------------------------
            // Positive particles
            // ---------------------------------------------

            histosPlus[particle.pid] =
                filtered.Filter("fSigned1Pt > 0")
                        .Histo1D(
                    {
                        (histName + "Plus").c_str(),
                        histTitle.c_str(),
                        nbins,
                        bins.data()
                    },
                    "fTPCInnerParam"
                );

            // ---------------------------------------------
            // Negative particles
            // ---------------------------------------------

            histosMinus[particle.pid] =
                filtered.Filter("fSigned1Pt < 0")
                        .Histo1D(
                    {
                        (histName + "Minus").c_str(),
                        histTitle.c_str(),
                        nbins,
                        bins.data()
                    },
                    "fTPCInnerParam"
                );
        }

        // -------------------------------------------------
        // Save histograms
        // -------------------------------------------------

        output.cd();

        for (const auto& particle : particles) {

            auto& hPlus = histosPlus.at(particle.pid);
            auto& hMinus = histosMinus.at(particle.pid);

            // ---------------------------------------------
            // Positive particles
            // ---------------------------------------------

            hPlus->SetLineColor(particle.color);
            hPlus->SetLineWidth(2);

            hPlus->GetXaxis()->SetTitle(
                "p_{TPC inner} (GeV/c)"
            );

            hPlus->GetYaxis()->SetTitle("Counts");

            hPlus->GetXaxis()->SetRangeUser(xmin, xmax);
            hPlus->SetMinimum(0.5);

            hPlus->Write();

            std::cout << "  "
                      << particle.name << "Plus"
                      << ": "
                      << hPlus->GetEntries()
                      << " entries" << std::endl;

            // ---------------------------------------------
            // Negative particles
            // ---------------------------------------------

            hMinus->SetLineColor(particle.color);
            hMinus->SetLineWidth(2);

            hMinus->GetXaxis()->SetTitle(
                "p_{TPC inner} (GeV/c)"
            );

            hMinus->GetYaxis()->SetTitle("Counts");

            hMinus->GetXaxis()->SetRangeUser(xmin, xmax);
            hMinus->SetMinimum(0.5);

            hMinus->Write();

            std::cout << "  "
                      << particle.name << "Minus"
                      << ": "
                      << hMinus->GetEntries()
                      << " entries" << std::endl;
        }
    };

    // -----------------------------------------------------
    // Process V0 and TOF trees
    // -----------------------------------------------------

    ProcessTree(
        chainV0,
        "V0",
        particlesV0
    );

    ProcessTree(
        chainTOF,
        "TPCTOF",
        particlesTOF
    );

    // -----------------------------------------------------
    // Finish
    // -----------------------------------------------------

    output.Close();

    std::cout << "\nHistograms saved to "
              << outputFile << std::endl;
}
