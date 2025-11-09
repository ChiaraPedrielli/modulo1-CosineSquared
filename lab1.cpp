#include "lab1.hpp"
#include "TCanvas.h"
#include "TF1.h"
#include "TGraphErrors.h"
#include <TH1F.h>
#include <TRandom3.h>
#include <cmath>
#include <ctime> //per la generazione di numeri casuali
#include <optional>
#include "TLatex.h"
#include "TROOT.h"

/*
=============================================   FOGLIO UNO   ========================================================
*/

CosineSquared::CosineSquared(double k_, double phi_, double b_)
    : k(k_), phi(phi_), b(b_) {
  f = new TF1("f", "pow(cos([0]*x+[1]),2)+[2]", 0, 3);
  f->SetParameters(k, phi, b);
}

void CosineSquared::DrawCosineSquared() {

  TCanvas *c = new TCanvas("c", "CosineSquared", 800, 600);
  f->Draw();
  c->SaveAs("function.png");
}

std::optional<std::vector<double>> CosineSquared ::GenerateRandom(
    int n_samples, int n_bins,
    bool a) { // a=true disegna isto a=false arrey delle altezze dei bins

  std::vector<double> samples; // Vettore per salvare i valori accettati

  while (samples.size() < n_samples) {
    double x =
        f->GetRandom(); // Estrae x casuale uniforme VEDI ALTERNATIVA SOTTO
    samples.push_back(x);
  }
  TH1F *hist = new TH1F("hist", "Campioni modulati secondo f(x);x;Frequenza",
                        n_bins, 0, 3);
  for (double x : samples) {
    hist->Fill(x); // Riempie l’istogramma con i valori generati
  }
  if (a == true) {
    TCanvas *c = new TCanvas("c", "GenerateRandom", 800, 600);
    hist->Draw();
    c->SaveAs("GenerateRandom.png");
    delete hist;
    hist = nullptr;
    return std::nullopt; // RITRONO VOID DI STD::OPTIONAL

  } else {
    std::vector<double> bin_heights;
    int n_bins = hist->GetNbinsX();
    // NORMALIZZAZIONE VEDI FOTO MARTED' SERA
    double norm = hist->GetEntries();
    double bin_width = hist->GetXaxis()->GetBinWidth(1); // larghezza di un bin

    for (int i = 1; i <= n_bins; ++i) {
      // Densità = (frequenza relativa) / (larghezza del bin)
      double height = (hist->GetBinContent(i) / norm) / bin_width;
      bin_heights.push_back(height);
    }

    delete hist;
    hist = nullptr;
    return bin_heights;
    // restituire array altezze dei bins GetBinError
  }

  return std::nullopt;
}

void CosineSquared::ComparisonBins(int b1, int b2, int b3, int b4) {
  std::vector<int> bins = {b1, b2, b3, b4};

  for (int b : bins) {
    std::vector<double> xbins; // vegttore con il valore centrale dei bin
    double bin_width = 3.0 / b;
    for (int i = 0; i < b; ++i) {
      double xi = bin_width * (i + 0.5);
      xbins.push_back(xi);
    }
    std::vector<std::vector<double>> matric;
    int n = 10000;
    matric.clear();
    // TRandom3 randGen(0);
    for (int i = 0; i < 1000; ++i) { // 0 per seed casuale da tempo
      // int random_number = randGen.Integer(10000 - 1000 + 1) + 1000;       //
      // randGen.Integer(N) genera un intero casuale da 0 a N-1  quindi
      // aggiungiamo 1000 per ottenere da 1000 a 10000
      // gRandom->SetSeed(time(nullptr));
      auto maybe_bins = GenerateRandom(
          n, b, false); // usa get random false èper array aletzze bins
      if (maybe_bins) {
        matric.push_back(*maybe_bins);
      } else {
        std::cerr
            << "Warning: GenerateRandom returned nullopt, retrying iteration "
            << i << std::endl;
      }
    }
    std::vector<std::vector<double>> traspost = Trasponi(matric);
    std::vector<double> means = CalcolaMedie(traspost);
    std::vector<double> Fmeanss = Fmeanbin(b);
    double RMSf = RMS(Fmeanss, means, b);
    std::vector<double> devstd = DevSTD(traspost, means, b);
    std::cout << "-----------AL VARIARE DEI BIN-----------\n";
    std::cout << "NUMERO BIN:" << b << "\n";
    // std::cout << "means.size() = " << means.size() << std::endl;

    std::cout << "Deviazioni standard: "
              << std::accumulate(devstd.begin(), devstd.end(), 0.0) /
                     devstd.size()
              << "\n";
    std::cout << "Accordo tra simulazione e funzione (RMS): " << RMSf << "\n";
    /*CHECK CHAT
   std::cout << "Esempio di valori medi:\n";
   for (int i=0; i<5; ++i) std::cout << "  " << means[i];
   std::cout << std::endl;*/

    // DISEGNA L'ULTIMO
    if (b == b4) {
      TCanvas *d = new TCanvas("d", "ComparisonB", 800, 600);

      // Calcola l’integrale della funzione su [0,3]
      double integral = f->Integral(0, 3);
      // std::cout << "Integrale f(x) [0,3] = " << integral << std::endl;

      // Crea funzione normalizzata f_norm(x) = f(x)/integrale
      TF1 *f_norm =
          new TF1("f_norm",
                  Form("(pow(cos(%f*x+%f),2)+%f)/%f", f->GetParameter(0),
                       f->GetParameter(1), f->GetParameter(2), integral),
                  0, 3);
      // double max = f_norm->GetMaximum();
      // std::cout << "Massimo della funzione"<< max<<"\n";
      f_norm->SetLineColor(kRed);
      f_norm->SetLineWidth(2);
      f_norm->SetNpx(1000);
      f_norm->SetTitle("Confronto funzione normalizzata e punti simulati "
                       "(ultimo numero di bin inserito);X;densità");

      // Disegna la funzione (crea assi)
      f_norm->Draw();
      if (xbins.size() != means.size()) {
        std::cerr << "dimensioni di x e y diverse in comparisonBins\n";
      }
      TGraphErrors *gr = new TGraphErrors(b, xbins.data(), means.data(),
                                          nullptr, devstd.data());

      // Ora i punti con barre d'errore sopra la curva
      gr->SetMarkerStyle(20);
      gr->SetMarkerSize(1.0);
      gr->SetMarkerColor(kBlue);
      gr->Draw("P E SAME");

      // Salva il grafico
      d->SaveAs("ComparisonBins.png");
    }
  }
}

void CosineSquared::ComparisonN(int n1, int n2, int n3, int n4) {
  // più simulazioni di n istogrammi per studiare l'andamento
  std::vector<int> simulations = {n1, n2, n3, n4};
  std::vector<double> xbins;
  for (int i = 0; i < 100; ++i) {
    double xi = 0.015 + 0.03 * i;
    xbins.push_back(xi);
  }

  std::vector<std::vector<double>> matric;

  for (int n : simulations) {
    matric.clear();
    // TRandom3 randGen(0);
    for (int i = 0; i < 1000; ++i) { // 0 per seed casuale da tempo
      // int random_number = randGen.Integer(10000 - 1000 + 1) + 1000;       //
      // randGen.Integer(N) genera un intero casuale da 0 a N-1  quindi
      // aggiungiamo 1000 per ottenere da 1000 a 10000
      // gRandom->SetSeed(time(nullptr)); PROBLEMA DEI RANDOM: ESCE SEMPRE LO
      // STESSO PERCHè IL SEED è LO STESSO
      auto maybe_bins = GenerateRandom(
          n, 100, false); // usa get random false èper array aletzze bins
      if (maybe_bins) {
        matric.push_back(*maybe_bins);
      } else {
        std::cerr
            << "Warning: GenerateRandom returned nullopt, retrying iteration "
            << i << std::endl;
      }
    }
    std::vector<std::vector<double>> traspost = Trasponi(matric);
    std::vector<double> means = CalcolaMedie(traspost);
    std::vector<double> Fmeanss = Fmeanbin(100);
    double RMSf = RMS(Fmeanss, means, 100);
    std::vector<double> devstd = DevSTD(traspost, means, 100);
    std::cout << "-----------AL VARIARE DEGLI EVENTI-----------\n";
    std::cout << "NUMERO EVENTI:" << n << "\n";
    // std::cout << "means.size() = " << means.size() << std::endl;

    std::cout << "Deviazioni standard: "
              << std::accumulate(devstd.begin(), devstd.end(), 0.0) /
                     devstd.size()
              << "\n";
    std::cout << "Accordo tra simulazione e funzione (RMS): " << RMSf << "\n";
    /*CHECK CHAT
   std::cout << "Esempio di valori medi:\n";
   for (int i=0; i<5; ++i) std::cout << "  " << means[i];
   std::cout << std::endl;*/

    // DISEGNA L'ULTIMO
    if (n == n4) {
      TCanvas *d = new TCanvas("d", "ComparisonN", 800, 600);

      // Calcola l’integrale della funzione su [0,3]
      double integral = f->Integral(0, 3);
      std::cout << "Integrale f(x) [0,3] = " << integral << std::endl;

      // Crea funzione normalizzata f_norm(x) = f(x)/integrale
      TF1 *f_norm =
          new TF1("f_norm",
                  Form("(pow(cos(%f*x+%f),2)+%f)/%f", f->GetParameter(0),
                       f->GetParameter(1), f->GetParameter(2), integral),
                  0, 3);
      double max = f_norm->GetMaximum();
      std::cout << "Massimo della funzione" << max << "\n";
      f_norm->SetLineColor(kRed);
      f_norm->SetLineWidth(2);
      f_norm->SetNpx(1000);
      f_norm->SetTitle("Confronto funzione normalizzata e punti simulati "
                       "(ultimo numero di eventi inserito);X;densità");

      // Disegna la funzione (crea assi)
      f_norm->Draw();
      TGraphErrors *gr = new TGraphErrors(xbins.size(), xbins.data(),
                                          means.data(), nullptr, devstd.data());

      // Ora i punti con barre d'errore sopra la curva
      gr->SetMarkerStyle(20);
      gr->SetMarkerSize(1.0);
      gr->SetMarkerColor(kBlue);
      gr->Draw("P E SAME");

      // Salva il grafico
      d->SaveAs("ComparisonN.png");
    }
  }
}

void CosineSquared::BinSmeering(int n, int bin) {
  auto bin_heights = *GenerateRandom(n, bin, false);

  double bin_width = 3.0 / bin;
  std::vector<std::vector<double>> container;
  for (auto x : bin_heights) {

    double count = x * n * bin_width;
    double mu = count;
    double sigma = sqrt(count);

    std::vector<double> values;
    for (int i = 0; i < 100; ++i) {
      double val = gRandom->Gaus(mu, sigma);
      if (val > 0) {
        values.push_back(val);
      }
    }

    double mean = TMath::Mean(values.begin(), values.end());
    double devstd = TMath::StdDev(values.begin(), values.end());
    // std::vector<double> bin_value{mean, devstd};
    container.push_back({mean, devstd});
    /*std::cout<<"media:"<<mean<<"\n";
    std::cout<<"dev std:"<<devstd<<"\n";*/
  }

  TH1F *h2 = new TH1F("h2", "Bin Smeering", bin, 0, 3);
  for (int i = 0; i < bin; ++i) {
    h2->SetBinContent(i + 1, container[i][0]);
    h2->SetBinError(i + 1, container[i][1]);
  }

  TCanvas *c4 = new TCanvas("c4", "Bin Smeering", 800, 600);
  h2->SetLineColor(kRed);
  h2->Draw("HIST");
  h2->Draw("E SAME");
  c4->SaveAs("Bin Smeering.png");
}

// LA SIMULAZIONE è PER 10000 EVENTI E 100 BIN, NON è PARAMETRIZZATA!!!
void CosineSquared::Parameters(int k_, int phi_, int b_, int inc1, int inc2,
                               int inc3) {
  std::vector<std::vector<double>> matric;
  for (int i = 0; i < 1000; ++i) {

    double abs1 = inc1 * k_;
    double abs2 = inc2 * phi_;
    double abs3 = inc3 * b_;

    double k = gRandom->Gaus(k_, abs1);
    double phi = gRandom->Gaus(phi_, abs2);
    double b = gRandom->Gaus(b_, abs3);
    auto bin_heights = GenerateRandom(10000, 100, false);

    if (bin_heights) {
      matric.push_back(*bin_heights);
    } else {
      std::cerr
          << "Warning: GenerateRandom returned nullopt, retrying iteration "
          << i << std::endl;
    }
  }
  std::vector<std::vector<double>> traspost = Trasponi(matric);
  std::vector<double> means = CalcolaMedie(traspost);
  // std::vector<double> Fmeanss=Fmeanbin(100); NON SERVE IN QUESAT FUNZIONE, SE
  // COMPILA CANCELLA double RMSf=RMS(Fmeanss, means, 100);
  std::vector<double> devstd = DevSTD(traspost, means, 100);

  // VA STAMPATO O BASTA FARE UN GRAFICO?
  std::cout
      << "-----------PROPAGAZIONE INCERTEZZA PARAMETRI SU BIN-----------\n";
  std::cout << "NUMERO EVENTI: 10000\n";
  std::cout << "NUMERO BIN: 100\n";
  std::cout << "Deviazioni standard dei bin:\n";
  for (int i = 0; i < 100; ++i) {
    std::cout << "bin " << i + 1 << ": " << devstd[i] << "\n";
  }

  // STAMPO L'ISTOGRAMMA
  TH1F *h3 = new TH1F("h3", "Propagazione incertezze dei parametri sui bin",
                      100, 0, 3);
  for (int i = 0; i < 100; ++i) {
    h3->SetBinContent(i + 1, means[i]);
    h3->SetBinError(i + 1, devstd[i]);
  }

  TCanvas *c5 = new TCanvas("c4", "Bin Smeering", 800, 600);
  h3->SetLineColor(kBlue);
  h3->Draw("HIST");
  h3->Draw("E SAME");
  c5->SaveAs("Propagation.png");
}

std::vector<std::vector<double>>
CosineSquared::Trasponi(const std::vector<std::vector<double>> &input) {
  if (input.empty())
    return {};

  int num_rows = input.size();    // 100 vettori
  int num_cols = input[0].size(); // Lunghezza di ogni vettore (es. 100)

  std::vector<std::vector<double>> output(num_cols); // creerà 100 vettori vuoti

  for (int col = 0; col < num_cols; ++col) {
    for (int row = 0; row < num_rows; ++row) {
      output[col].push_back(
          input[row][col]); // prendi il valore in posizione col da ogni vettore
    }
  }

  return output;
}

// Trasponi -> funzione che fa la trasposizione della matrice in input  (per noi
// è matric)
//  traspost -> è l'output di Trasponi(matric)
// trasposto -> variabile che tu inserisci nella funzione Calcolamedie (noi la
// usiamo su traspost)

std::vector<double>
CosineSquared::CalcolaMedie(const std::vector<std::vector<double>> &trasposto) {
  std::vector<double> medie;
  medie.reserve(trasposto.size()); // per la memoria, serve??
  for (const auto &v : trasposto) {
    if (v.empty()) {
      medie.push_back(0.0);
    } else {
      double sum = std::accumulate(v.begin(), v.end(), 0.0);
      double mean = sum / v.size();
      medie.push_back(mean);
    }
  }
  return medie;
}

std::vector<double> CosineSquared::Fmeanbin(int bin) {
  std::vector<double> meanF;
  for (int i = 0; i < bin; ++i) {
    double xi = 3 / bin * (i + 0.5);
    meanF.push_back(f->Eval(xi));
  }
  return meanF;
}

double CosineSquared::RMS(
    std::vector<double> Fmeanss, std::vector<double> mean,
    int bin) { // RMS: root means square (scarto quadratico medio)
  double sum = 0;
  for (int i = 0; i < b; ++i) {
    sum += std::pow((Fmeanss[i] - mean[i]), 2);
  }
  double rms = std::pow((sum / bin), 0.5);
  return rms;
}

std::vector<double>
CosineSquared::DevSTD(const std::vector<std::vector<double>> &traspost,
                      const std::vector<double> &means, const int bin) {
  std::vector<double> devstd{};
  double sum = 0;
  for (int i = 0; i < bin;
       ++i) { // i= numero bin istogrammi= numero righe di traspost
    sum = 0;
    std::vector<double> row = traspost[i];
    for (int j = 0; j < 1000; ++j) { // j=numero istogrammi considerati=elementi
                                     // di ogni riga di traspost
      sum += std::pow(means[i] - row[j], 2);
    }
    double devstd_i = std::pow(sum / (1000 - 1), 0.5);
    devstd.push_back(devstd_i);
  }
  return devstd;
}

/*
=============================================   FOGLIO DUE   ========================================================
*/


CosineSquared::CosineSquared(double k_, double phi_, double b_)
    : k(k_), phi(phi_), b(b_) {
  f = new TF1("f", "pow(cos([0]*x+[1]),2)+[2]", 0, 3);
  f->SetParameters(k, phi, b);
}

void CosineSquared::DrawCosineSquared() {

  TCanvas *c = new TCanvas("c", "CosineSquared", 800, 600);
  f->Draw();
  c->SaveAs("function.png");
}

std::optional<std::vector<double>> CosineSquared ::GenerateRandom(
    int n_samples, int n_bins,
    bool a) { // a=true disegna isto a=false arrey delle altezze dei bins

  std::vector<double> samples; // Vettore per salvare i valori accettati

  while (samples.size() < n_samples) {
    double x =
        f->GetRandom(); // Estrae x casuale uniforme VEDI ALTERNATIVA SOTTO
    samples.push_back(x);
  }
  TH1F *hist = new TH1F("hist", "Campioni modulati secondo f(x);x;Frequenza",
                        n_bins, 0, 3);
  for (double x : samples) {
    hist->Fill(x); // Riempie l’istogramma con i valori generati
  }
  if (a == true) {
    TCanvas *c = new TCanvas("c", "GenerateRandom", 800, 600);
    hist->Draw();
    c->SaveAs("GenerateRandom.png");
    delete hist;
    hist = nullptr;
    return std::nullopt; // RITRONO VOID DI STD::OPTIONAL

  } else {
    std::vector<double> bin_heights;
    int n_bins = hist->GetNbinsX();
    // NORMALIZZAZIONE VEDI FOTO MARTED' SERA
    double norm = hist->GetEntries();
    double bin_width = hist->GetXaxis()->GetBinWidth(1); // larghezza di un bin

    for (int i = 1; i <= n_bins; ++i) {
      // Densità = (frequenza relativa) / (larghezza del bin)
      double height = (hist->GetBinContent(i) / norm) / bin_width;
      bin_heights.push_back(height);
    }

    delete hist;
    hist = nullptr;
    return bin_heights;
    // restituire array altezze dei bins GetBinError
  }

  return std::nullopt;
}

void CosineSquared::FitFixedParameters(std::vector<double> hist) {

  // CREO LA FUNZIONE
  //  Calcola l’integrale della funzione su [0,3]
  double integral = f->Integral(0, 3);
  // std::cout << "Integrale f(x) [0,3] = " << integral << std::endl;

  // Crea funzione normalizzata f_norm(x) = f(x)/integrale
  TF1 *f_norm = new TF1(
      "f_norm", Form("(pow(cos([0]*x+[1]),2)+[2])/[3]", k, phi, b, integral), 0,
      3);

  f_norm->SetParameter(3, integral);
  f_norm->SetParameter(0, f->GetParameter(0));
  f_norm->SetParameter(1, f->GetParameter(1));
  f_norm->SetParameter(2, f->GetParameter(2));

  // CREO L'ISTOGRAMMA
  TH1F *hist_ =
      new TH1F("hist_", "istogramma fit a parametri fissati", 100, 0, 3);
  for (int i = 0; i < 100; ++i) {
    hist_->SetBinContent(i + 1, hist[i]);
  }

  // 🔹 Esegue il fit (solo normalizzazione eventualmente libera)
  hist_->Fit(f_norm, "RQ");

  // 🔹 Disegna il risultato
  TCanvas *h =
      new TCanvas("h_fit", "Fit funzione con parametri fissi", 800, 600);
  f_norm->SetLineColor(kRed);
  f_norm->SetLineWidth(2);
  f_norm->SetNpx(1000);
  f_norm->SetTitle("Fit a parametri fissati;X;densità");

  // Disegna la funzione (crea assi)
  f_norm->Draw();
  hist_->SetLineColor(kBlue);
  hist_->Draw("HIST SAME");

  // Salva il grafico
  h->SaveAs("FixedParamFit.png");
  std::cout << "=== RISULTATI DEL FIT ===" << std::endl;
  for (int i = 0; i < 3; ++i) {
    std::cout << "Parametro [" << i << "] = " << f_norm->GetParameter(i)
              << " ± " << f_norm->GetParError(i) << std::endl;
  }

  double chi2 = f_norm->GetChisquare();
  int ndf = f_norm->GetNDF();
  std::cout << ", Chi² ridotto = " << chi2 / ndf << std::endl;
}

// FUNZIONE CHE DATO UN VETTORE CON LE ALTEZZE DEI BIN DI UN ISTOGRAMMA
// RESTITUISCE LA FUNZIONE FITTATA
TF1 *CosineSquared::FitFunction(std::vector<double> hist) {

  // CREO LA FUNZIONE
  //  Calcola l’integrale della funzione su [0,3]
  double integral = f->Integral(0, 3);
  // std::cout << "Integrale f(x) [0,3] = " << integral << std::endl;

  // Crea funzione normalizzata f_norm(x) = f(x)/integrale
  TF1 *f_norm = new TF1("f_norm", "(pow(cos([0]*x+[1]),2)+[2])/[3]", 0, 3);

  f_norm->SetParameter(3, integral);
  f_norm->SetParameter(0, f->GetParameter(0));
  f_norm->SetParameter(1, f->GetParameter(1));
  f_norm->SetParameter(2, f->GetParameter(2));

  // CREO L'ISTOGRAMMA
  TH1F *hist1_ =
      new TH1F("hist1_", "istogramma fit a parametri fissati", 100, 0, 3);
  for (int i = 0; i < 100; ++i) {
    hist1_->SetBinContent(i + 1, hist[i]);
  }

  // 🔹 Esegue il fit (solo normalizzazione eventualmente libera)
  hist1_->Fit(f_norm, "RQ");

  return f_norm;
}

// E' SATTA FATTA CON IL NUMERO D BIN FISSO, SI PUò CAMBIARE
void CosineSquared::PrintResiduals(std::vector<double> hist) {
  // CREO L'ISTOGRAMMA
  TH1F *hist2_ =
      new TH1F("hist2_", "istogramma fit a parametri fissati", 100, 0, 3);
  for (int i = 0; i < 100; ++i) {
    hist2_->SetBinContent(i + 1, hist[i]);
  }

  TF1 *fit_func = FitFunction(hist);

  // vettore con i centri dei bin
  std::vector<double> xbins; // vegttore con il valore centrale dei bin
  double bin_width = 0.03;
  for (int i = 0; i < 100; ++i) {
    double xi = bin_width * (i + 0.5);
    xbins.push_back(xi);
  }

  // 🔹 Calcola residui
  std::vector<double> residuals;
  int n_bins = 100;
  for (int i = 1; i <= n_bins; ++i) {
    double x_center = xbins[i - 1];
    double h_val = hist[i - 1];
    double f_val = fit_func->Eval(x_center);
    residuals.push_back(h_val - f_val);
  }

  // 🔹 Stampa residui
  std::cout << "Bin\tx_center\tResiduo\n";
  for (int i = 0; i < n_bins; ++i) {
    std::cout << i + 1 << "\t" << xbins[i] << "\t" << residuals[i] << "\n";
  }

  delete fit_func;
}

void CosineSquared::ChangingParameters(std::vector<double> hist, int par,
                                       double min, double max, double pace) {
  if (min >= max) {
    std::cerr << "range inserito non valido\n";
  }
  if (par >= 3) {
    std::cerr << "parametro scelto non valido ( range numeri: [0,2])\n";
  }
  if (pace >= (max - min)) {
    std::cerr << "passo inserito non valido\n";
  }
  // per risolvere il problema std::bad_alloc
  if ((max - min) / pace > 10000) {
    std::cerr
        << "Troppi fit richiesti, ridurre il range o aumentare il passo\n";
    return;
  }

  if (hist.size() < 100) {
    std::cerr << "Il vettore hist ha meno di 100 elementi\n";
    return;
  }
  if (!f) {
    std::cerr << "Errore: funzione f non inizializzata\n";
    return;
  }

  TH1F *hist3_ =
      new TH1F("hist3_", "istogramma fit a parametri fissati", 100, 0, 3);
  for (int i = 0; i < 100; ++i) {
    hist3_->SetBinContent(i + 1, hist[i]);
  }
  hist3_->SetDirectory(
      nullptr); // consigliato da chatgpt per non avere l'errore di memoria

  // CREO FUNZIONE
  double integral = f->Integral(0, 3);
  std::cout << "integrale:" << integral << "\n";

  if (std::abs(integral) < 1e-10) {
    std::cerr
        << "Errore: integrale nullo, impossibile normalizzare la funzione\n";
    delete hist3_;
    return;
  }

  // Crea funzione normalizzata
  TF1 *f_norm = new TF1("f_norm", "(pow(cos([0]*x+[1]),2)+[2])/[3]", 0, 3);

  // vettore con tutti i valori del aprametro variabile che useremo per i fit
  std::vector<double> val_par;
  double pos = min;

  while (pos <= max) {
    val_par.push_back(pos);
    pos += pace;
  }

  // vettori per stampare grafico
  std::vector<double> par_gr;
  std::vector<double> chi_gr;

  for (int i = 0; i < val_par.size(); ++i) {

    std::vector<int> regulator;
    if (par == 0) {
      regulator.push_back(1);
      regulator.push_back(2);
    }
    if (par == 1) {
      regulator.push_back(0);
      regulator.push_back(2);
    }
    if (par == 2) {
      regulator.push_back(0);
      regulator.push_back(1);
    }

    f_norm->SetParameter(3, integral);
    f_norm->SetParameter(par, val_par[i]);
    f_norm->SetParameter(regulator[0], f->GetParameter(regulator[0]));
    f_norm->SetParameter(regulator[1], f->GetParameter(regulator[1]));

    if (!std::isfinite(val_par[i]) ||
        !std::isfinite(f->GetParameter(regulator[0])) ||
        !std::isfinite(f->GetParameter(regulator[1]))) {
      std::cerr << "Parametri non validi, salto il fit\n";
      continue;
    }

    hist3_->Fit(f_norm, "RQ");
    std::cout << "=== RISULTATI DEL FIT VARIANDO IL PARAMETRO " << par
              << " ===" << std::endl;
    for (int i = 0; i < 3; ++i) {
      std::cout << "Parametro [" << i << "] = " << f_norm->GetParameter(i)
                << " ± " << f_norm->GetParError(i) << std::endl;
    }

    double chi2 = f_norm->GetChisquare();
    int ndf = f_norm->GetNDF();
    if (ndf == 0) {
      std::cerr << "Errore: gradi di libertà nulli, impossibile calcolare chi² "
                   "ridotto\n";
    } else {
      std::cout << ", Chi² ridotto = " << chi2 / ndf << std::endl;
    }
    par_gr.push_back(val_par[i]);
    chi_gr.push_back(chi2 / ndf);
  }

  //per evitare che se chiami la funzione più volta sovrascriva le immagini
  std::string cname = "h_chi_" + std::to_string(par); //stringa che sarà il nome univoco della canva
  TCanvas *h_chi = new TCanvas(cname.c_str(), "Profilo chi quadro ridotto", 800, 600);

  TGraph *chi = new TGraph(par_gr.size(), par_gr.data(), chi_gr.data());
  chi->SetTitle("Chi^2 ridotto vs parametro;Parametro;Chi^2/NDF");
  chi->SetMarkerStyle(20);
  chi->SetMarkerSize(0.8);
  chi->SetLineWidth(2);
  chi->Draw("APL");

  std::string filename = "chi2_vs_param_" + std::to_string(par) + ".png"; //file di output univoco
  h_chi->SaveAs(filename.c_str());//salva l'immagine nel file

  delete hist3_;
}