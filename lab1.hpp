#ifndef LAB1_HPP
#define LAB1_HPP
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
  void ComparisonN(int n1, int n2, int n3, int n4);
  void ComparisonBins(int b1, int b2, int b3, int b4);
  void BinSmeering(int n, int bin);
  void Parameters(int k_, int phi_, int b_, int inc1, int inc2, int inc3);
  std::vector<std::vector<double>>
  Trasponi(const std::vector<std::vector<double>> &input);
  std::vector<double>
  CalcolaMedie(const std::vector<std::vector<double>> &trasposto);
  std::vector<double> Fmeanbin(int bin);
  double RMS(std::vector<double> Fmeanss, std::vector<double> mean, int bin);
  std::vector<double> DevSTD(const std::vector<std::vector<double>> &traspost,
                             const std::vector<double> &means, const int bin);
  void FitFixedParameters(std::vector<double> hist);
  void PrintResiduals(std::vector<double> hist); // Calcola e stampa i
  // residui tra istogramma e funzione teorica scalata
  TF1 *FitFunction(std::vector<double> hist);
  void ChangingParameters(std::vector<double> hist, int par, double min, double max, double pace);
  // restituisce i chi quadro che si ottengono variando il aprametro i(0 k, 1
  // phi, 2 b) nel range [min,max] con passo pace.
};

#endif
