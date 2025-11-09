// PER COMPIALRE:
// conda activate root-env
// g++ main.cpp lab1.cpp $(root-config --cflags --glibs) -o programma

#include "lab1.hpp"
#include <iostream>

int main() {
  double k;
  double phi;
  double b;
  std::cout << "inserire i parametri k, phi e b ";
  std::cin >> k >> phi >> b;

  //FOGLIO UNO

  CosineSquared f(k, phi, b);
  f.DrawCosineSquared();
  f.GenerateRandom(10000, 100, true);
  f.ComparisonN(500, 1000, 5000, 10000);
  f.ComparisonBins(10, 50, 100, 150);
  f.BinSmeering(10000, 100);
  f.Parameters(5.2, 1.8, 0.2, 0.02, 0.05, 0.01);

  // FOGLIO DUE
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
