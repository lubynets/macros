// ---------------------------------------------------------
// Particle information
// ---------------------------------------------------------

struct ParticlePlot {
    std::string name;
    std::string labelPlus;
    std::string labelMinus;
    Color_t color;
};

// ---------------------------------------------------------
// Main macro
// ---------------------------------------------------------

void PlotTPCInnerParamPDF(
    const char* inputFile = "PlotTPCInnerParam.root",
    const char* outputPDF = "PlotTPCInnerParam.pdf")
{
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0);

    // -----------------------------------------------------
    // Histogram configuration
    // -----------------------------------------------------

    const double xmin = 0.04;
    const double xmax = 20.0;

    // -----------------------------------------------------
    // Particle species
    // -----------------------------------------------------

    const std::vector<ParticlePlot> particlesV0 = {
        {"Electron", "e^{+}",   "e^{-}",    kRed+1},
        {"Pion",     "#pi^{+}", "#pi^{-}",  kBlue+1},
        {"Kaon",     "K^{+}",   "K^{-}",    kGreen+2},
        {"Proton",   "p",       "#bar{p}",  kMagenta+1}
    };

    const std::vector<ParticlePlot> particlesTOF = {
        {"Pion",     "#pi^{+}", "#pi^{-}",  kBlue+1},
        {"Kaon",     "K^{+}",   "K^{-}",    kGreen+2},
        {"Proton",   "p",       "#bar{p}",  kMagenta+1},
        {"Deuteron", "d",       "#bar{d}",  kOrange+7},
        {"Triton",   "t",       "#bar{t}",  kCyan+2}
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
    // Create canvas
    // -----------------------------------------------------

    TCanvas canvas(
        "cTPCInnerParamPDF",
        "TPC inner momentum distributions",
        1000,
        800
    );

    std::string pdfName = outputPDF;

    int nPages = 0;

    // -----------------------------------------------------
    // Function to plot positive and negative particles
    // -----------------------------------------------------

    auto PlotParticles = [&](
        const std::string& treeLabel,
        const std::vector<ParticlePlot>& particles)
    {
        for (const auto& particle : particles) {

            // ---------------------------------------------
            // Histogram names
            // ---------------------------------------------

            std::string histName =
                "hTPCInnerParam_" +
                treeLabel + "_" +
                particle.name;

            std::string histNamePlus =
                histName + "Plus";

            std::string histNameMinus =
                histName + "Minus";

            // ---------------------------------------------
            // Read histograms
            // ---------------------------------------------

            TH1D* hPlus = nullptr;
            TH1D* hMinus = nullptr;

            file->GetObject(
                histNamePlus.c_str(),
                hPlus
            );

            file->GetObject(
                histNameMinus.c_str(),
                hMinus
            );

            if (!hPlus || !hMinus) {

                std::cerr << "Missing histograms for "
                          << treeLabel << " "
                          << particle.name
                          << std::endl;

                continue;
            }

            // ---------------------------------------------
            // Canvas configuration
            // ---------------------------------------------

            canvas.Clear();
            canvas.cd();

            canvas.SetLogx(1);
            canvas.SetLogy(0);

            canvas.SetTicks(1, 1);

            canvas.SetLeftMargin(0.13);
            canvas.SetRightMargin(0.05);
            canvas.SetBottomMargin(0.12);
            canvas.SetTopMargin(0.08);

            // ---------------------------------------------
            // Positive particles: solid line
            // ---------------------------------------------

            hPlus->SetLineColor(particle.color);
            hPlus->SetLineWidth(2);
            hPlus->SetLineStyle(1);
            hPlus->SetFillStyle(0);

            // ---------------------------------------------
            // Negative particles: dashed line
            // ---------------------------------------------

            hMinus->SetLineColor(particle.color);
            hMinus->SetLineWidth(2);
            hMinus->SetLineStyle(2);
            hMinus->SetFillStyle(0);

            // ---------------------------------------------
            // Histogram title and axes
            // ---------------------------------------------

            std::string histTitle =
                particle.name + " (" + treeLabel + ")";

            hPlus->SetTitle(histTitle.c_str());

            hPlus->GetXaxis()->SetTitle(
                "p_{TPC inner} (GeV/c)"
            );

            hPlus->GetYaxis()->SetTitle("Counts");

            hPlus->GetXaxis()->SetRangeUser(
                xmin, xmax
            );

            hMinus->GetXaxis()->SetRangeUser(
                xmin, xmax
            );

            hPlus->GetXaxis()->SetTitleSize(0.045);
            hPlus->GetYaxis()->SetTitleSize(0.045);

            hPlus->GetXaxis()->SetLabelSize(0.04);
            hPlus->GetYaxis()->SetLabelSize(0.04);

            hPlus->GetYaxis()->SetTitleOffset(1.3);

            // ---------------------------------------------
            // Common Y-axis range
            // ---------------------------------------------

            double maxY = std::max(
                hPlus->GetMaximum(),
                hMinus->GetMaximum()
            );

            hPlus->SetMinimum(0.0);

            hPlus->SetMaximum(
                maxY > 0.0 ? 1.25 * maxY : 1.0
            );

            // ---------------------------------------------
            // Draw histograms
            // ---------------------------------------------

            hPlus->Draw("HIST");
            hMinus->Draw("HIST SAME");

            // ---------------------------------------------
            // Legend
            // ---------------------------------------------

            TLegend legend(0.60, 0.73, 0.92, 0.89);

            legend.SetBorderSize(0);
            legend.SetFillStyle(0);
            legend.SetTextSize(0.035);

            legend.AddEntry(
                hPlus,
                Form(
                    "%s (%.0f entries)",
                    particle.labelPlus.c_str(),
                    hPlus->GetEntries()
                ),
                "l"
            );

            legend.AddEntry(
                hMinus,
                Form(
                    "%s (%.0f entries)",
                    particle.labelMinus.c_str(),
                    hMinus->GetEntries()
                ),
                "l"
            );

            legend.Draw();

            // ---------------------------------------------
            // Update canvas
            // ---------------------------------------------

            canvas.RedrawAxis();
            canvas.Modified();
            canvas.Update();

            // ---------------------------------------------
            // Open PDF before the first page
            // ---------------------------------------------

            if (nPages == 0) {
                canvas.Print(
                    (pdfName + "[").c_str()
                );
            }

            // ---------------------------------------------
            // Print current page
            // ---------------------------------------------

            canvas.Print(
                pdfName.c_str(),
                Form(
                    "Title:%s - %s",
                    treeLabel.c_str(),
                    particle.name.c_str()
                )
            );

            ++nPages;

            std::cout << "Page " << nPages << ": "
                      << treeLabel << " "
                      << particle.name
                      << std::endl;

            canvas.Clear();
        }
    };

    // -----------------------------------------------------
    // Plot V0 distributions
    // -----------------------------------------------------

    PlotParticles(
        "V0",
        particlesV0
    );

    // -----------------------------------------------------
    // Plot TOF distributions
    // -----------------------------------------------------

    PlotParticles(
        "TPCTOF",
        particlesTOF
    );

    // -----------------------------------------------------
    // Close PDF
    // -----------------------------------------------------

    if (nPages > 0) {

        canvas.Print(
            (pdfName + "]").c_str()
        );

        std::cout << "\nPDF saved to "
                  << outputPDF << std::endl;

        std::cout << "Total pages: "
                  << nPages << std::endl;

    } else {

        std::cerr << "No histograms were plotted."
                  << std::endl;
    }
}
