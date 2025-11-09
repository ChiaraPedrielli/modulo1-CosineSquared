#include "lab2.hpp"
#include <TCanvas.h>
#include <TH1F.h>
#include <iostream>

int main() {
  // INPUT ALL'UTENTE
  double k;
  double phi;
  double b;
  std::cout << "inserire i parametri k, phi e b ";
  std::cin >> k >> phi >> b;

  CosineSquared f(k, phi, b);
  f.DrawCosineSquared();
  f.GenerateRandom(10000, 100, true);

  // Parametri di studio
  int N = 5000; // eventi generati in ogni run
  int B = 50;   // numero di bin
  int R = 100;  // numero di rigenerazioni

  // f.StudyRegenerationUncertainty(N, B, R);

  // PARAMETRI FISSATI
  CosineSquared cs(5.2, 1.8, 0.2); // k=2.0, phi=0.5, b=0.1
  std::vector<double> hist = *(cs.GenerateRandom(
      10000, 100, false));     // Genera istogramma con metodo del rifiuto
  cs.FitFixedParameters(hist); // Esegue fit con parametri fissati
  cs.PrintResiduals(hist);     // stampa residui
  cs.ChangingParameters(hist, 0, 4.7, 5.9, 0.1);
  cs.ChangingParameters(hist, 1, 1.2, 2.2, 0.1);
  cs.ChangingParameters(hist, 2, 0.1, 0.5, 0.1);

  // void CosineSquared::ChangingParameters(std::vector<double> hist, int par,
  // int min, int max,int pace)

  return 0;
}