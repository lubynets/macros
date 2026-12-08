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
    const char* outputFile = "TPCInnerParamHistos.root")
{
    // Enable multithreading
    ROOT::EnableImplicitMT();

    gStyle->SetOptStat(0);

    // -----------------------------------------------------
    // Histogram configuration
    // -----------------------------------------------------

    const int nbins = 200;
    const double xmin = 0.1;
    const double xmax = 10.0;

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

        // Store lazy histogram results
        std::map<int, ROOT::RDF::RResultPtr<TH1D>> histos;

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

            histos[particle.pid] =
                filtered.Histo1D(
                    {
                        histName.c_str(),
                        histTitle.c_str(),
                        nbins,
                        bins.data()
                    },
                    "fTPCInnerParam"
                );
        }

        // -------------------------------------------------
        // Create canvas
        // -------------------------------------------------

        TCanvas canvas(
            ("c_" + treeLabel).c_str(),
            treeLabel.c_str(),
            1000,
            800
        );

        canvas.SetLogx();
        canvas.SetLogy();

        TLegend legend(0.65, 0.65, 0.88, 0.88);
        legend.SetBorderSize(0);
        legend.SetFillStyle(0);

        bool first = true;

        // -------------------------------------------------
        // Draw and save histograms
        // -------------------------------------------------

        output.cd();

        for (const auto& particle : particles) {

            auto& h = histos.at(particle.pid);

            h->SetLineColor(particle.color);
            h->SetLineWidth(2);

            h->GetXaxis()->SetTitle(
                "p_{TPC inner} (GeV/c)"
            );

            h->GetYaxis()->SetTitle("Counts");

            h->GetXaxis()->SetRangeUser(xmin, xmax);

            h->SetMinimum(0.5);

            if (first) {
                h->Draw("HIST");
                first = false;
            } else {
                h->Draw("HIST SAME");
            }

            legend.AddEntry(
                h.GetPtr(),
                particle.name.c_str(),
                "l"
            );

            // Save histogram
            h->Write();

            std::cout << "  "
                      << particle.name
                      << ": "
                      << h->GetEntries()
                      << " entries" << std::endl;
        }

        legend.Draw();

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
