#include "lab2.hpp"
#include "TCanvas.h"
#include "TF1.h"
#include "TGraphErrors.h"
#include "TLatex.h"
#include "TROOT.h"
#include <TH1F.h>
#include <TRandom3.h>
#include <cmath>
#include <optional>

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
