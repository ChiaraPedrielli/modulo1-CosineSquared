#ifndef LAB2_HPP
#define LAB2_HPP
#include "TCanvas.h"
#include "TF1.h"
#include <optional>

class CosineSquared {
private:
  double k;
  double phi;
  double b;
  TF1 *f;

public:
  CosineSquared(double k_, double phi_, double b_);

  void DrawCosineSquared();
  std::optional<std::vector<double>> GenerateRandom(int n_samples, int n_bins,
                                                    bool a);
  // void StudyRegenerationUncertainty(int n_samples, int B, int n_repeats);
  void FitFixedParameters(std::vector<double> hist);
  void PrintResiduals(std::vector<double> hist); // Calcola e stampa i
  // residui tra istogramma e funzione teorica scalata
  TF1 *FitFunction(std::vector<double> hist);
  void ChangingParameters(std::vector<double> hist, int par, double min,
                          double max, double pace);
  // restituisce i chi quadro che si ottengono variando il aprametro i(0 k, 1
  // phi, 2 b) nel range [min,max] con passo pace.
};

#endif