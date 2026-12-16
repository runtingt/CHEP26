template <typename Operation>
inline Double_t opInterpolate(RooArgList const& coefList, RooArgList const& funcList, Double_t const pdfFloorVal,
                                    Double_t const quadraticRegion, Int_t const quadraticAlgo, const RooArgSet* normSet2=nullptr)
{
   // Do running sum of coef/func pairs, calculate lastCoef.
   RooAbsReal* func = &dynamic_cast<RooAbsReal&>(funcList[0]);
   Double_t central = func->getVal();
   Double_t value = central;

   Operation op;

   for (int iCoef = 0; iCoef < coefList.getSize(); ++iCoef) {
      Double_t coefVal = dynamic_cast<RooAbsReal&>(coefList[iCoef]).getVal(normSet2);
      RooAbsReal* funcUp = &dynamic_cast<RooAbsReal&>(funcList[(2 * iCoef) + 1]);
      RooAbsReal* funcDn = &dynamic_cast<RooAbsReal&>(funcList[(2 * iCoef) + 2]);
      value = op(value, interpolate(coefVal, central, funcUp->getVal(), funcDn->getVal(), quadraticRegion, quadraticAlgo));
   }
   return ( value > 0. ? value : pdfFloorVal);
}

inline int parametricHistFindBin(const int N_bins, std::vector<double> const& bins, const double x) {
  return parametricHistFindBin(N_bins, bins.data(), x);
}
