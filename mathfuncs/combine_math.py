"""combine's codegen math functions (HiggsAnalysis/CombinedLimit/interface/CombineMathFuncs.h, v10.6.0).

Written in the Python subset that py2cpp.py translates to the C++ header. The control flow and the order of
every arithmetic operation follow the C++. Pointers are numpy float64 arrays, or None for nullptr; the void
functions write to `out` in place. Where the C++ gives inf or NaN on Python floats (division by zero, log or
fractional power of a number <= 0), Python raises ZeroDivisionError or ValueError.
"""

import math

from cxx import Bool, ConstPtr, CStr, Double, Double_t, Int, Int_t, Ptr, SizeT, nullptr, offset, verbatim

# "": a blank line between the include groups
CXX_INCLUDES = ("RooAbsReal.h", "RooArgList.h", "RooArgSet.h", "RooConstVar.h", "RtypesCore.h", "", "cmath")


def smoothStepFunc(x: Double, smoothRegion: Double) -> Double:
    if abs(x) >= smoothRegion:
        return +1 if x > 0 else -1
    xnorm: Double = x / smoothRegion
    xnorm2: Double = xnorm * xnorm
    return 0.125 * xnorm * (xnorm2 * (3.0 * xnorm2 - 10.0) + 15)


def fastVerticalInterpHistPdf2(
    nBins: Int,
    nCoefs: Int,
    coefs: ConstPtr,
    nominal: ConstPtr,
    binWidth: ConstPtr,
    morphsSum: ConstPtr,
    morphsDiff: ConstPtr,
    smoothRegion: Double,
    out: Ptr,
) -> None:
    """Applies all morphs one by one to each bin."""
    for iBin in range(nBins):
        out[iBin] = nominal[iBin]

    normSum: Double = 0.0

    for iBin in range(nBins):
        for iCoef in range(nCoefs):
            sum: ConstPtr = offset(morphsSum, iCoef * nBins)
            diff: ConstPtr = offset(morphsDiff, iCoef * nBins)
            x: Double = coefs[iCoef]
            a: Double = 0.5 * x
            b: Double = smoothStepFunc(x, smoothRegion)

            out[iBin] += a * (diff[iBin] + b * sum[iBin])

        out[iBin] = max(1e-9, out[iBin])
        normSum += out[iBin] * binWidth[iBin]

    if normSum > 0.0:
        normSumInv: Double = 1.0 / normSum
        for iBin in range(nBins):
            out[iBin] *= normSumInv


def fastVerticalInterpHistPdf2D2(
    nBinsX: Int,
    nBinsY: Int,
    nCoefs: Int,
    coefs: ConstPtr,
    nominal: ConstPtr,
    binWidth: ConstPtr,
    morphsSum: ConstPtr,
    morphsDiff: ConstPtr,
    smoothRegion: Double,
    out: Ptr,
) -> None:
    """Applies all morphs one by one to each bin."""
    nBins: Int = nBinsX * nBinsY

    for iBin in range(nBins):
        out[iBin] = nominal[iBin]

    for iBinX in range(nBinsX):
        normSum: Double = 0.0

        for iBinY in range(nBinsY):
            iBin: Int = iBinY + nBinsY * iBinX
            for iCoef in range(nCoefs):
                sum: ConstPtr = offset(morphsSum, iCoef * nBinsY)
                diff: ConstPtr = offset(morphsDiff, iCoef * nBinsY)
                x: Double = coefs[iCoef]
                a: Double = 0.5 * x
                b: Double = smoothStepFunc(x, smoothRegion)

                out[iBin] += a * (diff[iBin] + b * sum[iBin])

            out[iBin] = max(1e-9, out[iBin])
            normSum += out[iBin] * binWidth[iBin]

        if normSum > 0.0:
            normSumInv: Double = 1.0 / normSum
            for iBinY in range(nBinsY):
                iBin: Int = iBinY + nBinsY * iBinX
                out[iBin] *= normSumInv


def logKappaForX(theta: Double, logKappaLow: Double, logKappaHigh: Double) -> Double:
    """For |theta| < 0.5, interpolate between log(kappaHigh) and -log(kappaLow)
       logKappa(x) = avg + halfdiff * h(2x)
    where h(x) is the 5th order polynomial
       h(x) = (3 x^5 - 10 x^3 + 15 x)/8;
    chosen so that h(x) satisfies the following:
         h (+/-1) = +/-1
         h'(+/-1) = 0
         h"(+/-1) = 0
    """
    logKappa: Double = 0.0

    if abs(theta) >= 0.5:
        logKappa = logKappaHigh if theta >= 0 else -logKappaLow
    else:
        logKhi: Double = logKappaHigh
        logKlo: Double = -logKappaLow
        avg: Double = 0.5 * (logKhi + logKlo)
        halfdiff: Double = 0.5 * (logKhi - logKlo)
        twox: Double = theta + theta
        twox2: Double = twox * twox
        alpha: Double = 0.125 * twox * (twox2 * (3 * twox2 - 10.0) + 15.0)
        logKappa = avg + alpha * halfdiff

    return logKappa


def asymPow(theta: Double, kappaLow: Double, kappaHigh: Double) -> Double:
    return math.exp(logKappaForX(theta, math.log(kappaLow), math.log(kappaHigh)) * theta)


def processNormalization(
    nominalValue: Double,
    nThetas: SizeT,
    nAsymmThetas: SizeT,
    nOtherFactors: SizeT,
    thetas: ConstPtr,
    logKappas: ConstPtr,
    asymmThetas: ConstPtr,
    asymmLogKappasLow: ConstPtr,
    asymmLogKappasHigh: ConstPtr,
    otherFactors: ConstPtr,
) -> Double:
    logVal: Double = 0.0
    for i in range(nThetas):
        logVal += thetas[i] * logKappas[i]
    for i in range(nAsymmThetas):
        x: Double = asymmThetas[i]
        logVal += x * logKappaForX(x, asymmLogKappasLow[i], asymmLogKappasHigh[i])
    norm: Double = nominalValue
    norm *= math.exp(logVal)
    for i in range(nOtherFactors):
        norm *= otherFactors[i]
    return norm


def interpolate(
    coeff: Double_t,
    central: Double_t,
    fUp: Double_t,
    fDn: Double_t,
    quadraticRegion: Double_t,
    quadraticAlgo: Int_t,
) -> Double_t:
    """Interpolation (from VerticalInterpPdf)

    quadratic interpolation coefficients between the three
    quadraticAlgo 0: quadratic interpolation null at zero and continuous at boundaries, but not differentiable
    at boundaries
    conditions:
      c_up (+quadraticRegion) = +quadraticRegion
      c_cen(+quadraticRegion) = -quadraticRegion
      c_dn (+quadraticRegion) = 0
      c_up (-quadraticRegion) = 0
      c_cen(-quadraticRegion) = -quadraticRegion
      c_dn (-quadraticRegion) = +quadraticRegion
      c_up(0) = c_dn(0) = c_cen(0) = 0
    quadraticAlgo 1: quadratic interpolation that is everywhere differentiable, but it's not null at zero
    conditions on the function
      c_up (+quadraticRegion) = +quadraticRegion
      c_cen(+quadraticRegion) = -quadraticRegion
      c_dn (+quadraticRegion) = 0
      c_up (-quadraticRegion) = 0
      c_cen(-quadraticRegion) = -quadraticRegion
      c_dn (-quadraticRegion) = +quadraticRegion
    conditions on the derivatives
      c_up '(+quadraticRegion) = +1
      c_cen'(+quadraticRegion) = -1
      c_dn '(+quadraticRegion) = 0
      c_up '(-quadraticRegion) = 0
      c_cen'(-quadraticRegion) = +1
      c_dn '(-quadraticRegion) = -1
    other quadraticAlgo: P(6) interpolation that is everywhere differentiable and null at zero
    === how the algorithm works, in theory ===
    let  dhi = h_hi - h_nominal
         dlo = h_lo - h_nominal
    and x be the morphing parameter
    we define alpha = x * 0.5 * ((dhi-dlo) + (dhi+dlo)*smoothStepFunc(x));
    which satisfies:
        alpha(0) = 0
        alpha(+1) = dhi
        alpha(-1) = dlo
        alpha(x >= +1) = |x|*dhi
        alpha(x <= -1) = |x|*dlo
        alpha is continuous and has continuous first and second derivative, as smoothStepFunc has them
    === and in practice ===
    we already have computed the histogram for diff=(dhi-dlo) and sum=(dhi+dlo)
    so we just do template += (0.5 * x) * (diff + smoothStepFunc(x) * sum)
    """
    if quadraticAlgo == -1:
        kappa: Double_t = fUp / central if coeff > 0 else central / fDn
        return math.pow(kappa, math.sqrt(math.pow(coeff, 2)))

    if math.fabs(coeff) >= quadraticRegion:
        return coeff * (fUp - central if coeff > 0 else central - fDn)
    if quadraticAlgo == 0:
        c_up: Double_t = +coeff * (quadraticRegion + coeff) / (2 * quadraticRegion)
        c_dn: Double_t = -coeff * (quadraticRegion - coeff) / (2 * quadraticRegion)
        c_cen: Double_t = -coeff * coeff / quadraticRegion
        return (c_up * fUp) + (c_dn * fDn) + (c_cen * central)
    if quadraticAlgo == 1:
        c_up: Double_t = (quadraticRegion + coeff) * (quadraticRegion + coeff) / (4 * quadraticRegion)
        c_dn: Double_t = (quadraticRegion - coeff) * (quadraticRegion - coeff) / (4 * quadraticRegion)
        c_cen: Double_t = -c_up - c_dn
        return (c_up * fUp) + (c_dn * fDn) + (c_cen * central)
    cnorm: Double_t = coeff / quadraticRegion
    cnorm2: Double_t = math.pow(cnorm, 2)
    hi: Double_t = fUp - central
    lo: Double_t = fDn - central
    sum: Double_t = hi + lo
    diff: Double_t = hi - lo
    a: Double_t = coeff / 2.0
    b: Double_t = 0.125 * cnorm * (cnorm2 * (3.0 * cnorm2 - 10.0) + 15.0)
    result: Double_t = a * (diff + b * sum)
    return result


def additiveInterpolate(
    coefList: ConstPtr,
    nCoeffs: SizeT,
    funcList: ConstPtr,
    nFuncs: SizeT,
    pdfFloorVal: Double_t,
    quadraticRegion: Double_t,
    quadraticAlgo: Int_t,
) -> Double_t:
    """Running sum of the interpolated coef/func pairs."""
    central: Double_t = funcList[0]
    value: Double_t = central

    for iCoef in range(nCoeffs):
        coefVal: Double = coefList[iCoef]
        funcUp: Double = funcList[(2 * iCoef) + 1]
        funcDn: Double = funcList[(2 * iCoef) + 2]
        value += interpolate(coefVal, central, funcUp, funcDn, quadraticRegion, quadraticAlgo)
    return value if value > 0.0 else pdfFloorVal


def multiplicativeInterpolate(
    coefList: ConstPtr,
    nCoeffs: SizeT,
    funcList: ConstPtr,
    nFuncs: SizeT,
    pdfFloorVal: Double_t,
    quadraticRegion: Double_t,
    quadraticAlgo: Int_t,
) -> Double_t:
    central: Double_t = funcList[0]
    value: Double_t = central

    for iCoef in range(nCoeffs):
        coefVal: Double = coefList[iCoef]
        funcUp: Double = funcList[(2 * iCoef) + 1]
        funcDn: Double = funcList[(2 * iCoef) + 2]
        value *= interpolate(coefVal, central, funcUp, funcDn, quadraticRegion, quadraticAlgo)
    return value if value > 0.0 else pdfFloorVal


def verticalInterpolate(
    coefList: ConstPtr,
    nCoeffs: SizeT,
    funcList: ConstPtr,
    nFuncs: SizeT,
    pdfFloorVal: Double,
    quadraticRegion: Double,
    quadraticAlgo: Int_t,
) -> Double_t:
    value: Double_t = pdfFloorVal
    if quadraticAlgo >= 0:
        value = additiveInterpolate(coefList, nCoeffs, funcList, nFuncs, pdfFloorVal, quadraticRegion, quadraticAlgo)
    else:
        value = multiplicativeInterpolate(
            coefList, nCoeffs, funcList, nFuncs, pdfFloorVal, quadraticRegion, quadraticAlgo
        )
    return value


def verticalInterpPdfIntegral(
    coefList: ConstPtr,
    nCoeffs: SizeT,
    funcIntList: ConstPtr,
    nFuncs: SizeT,
    pdfFloorVal: Double,
    integralFloorVal: Double,
    quadraticRegion: Double,
    quadraticAlgo: Int_t,
) -> Double_t:
    value: Double = additiveInterpolate(
        coefList, nCoeffs, funcIntList, nFuncs, pdfFloorVal, quadraticRegion, quadraticAlgo
    )
    normVal: Double = 1
    result: Double = 0
    if normVal > 0.0:
        result = value / normVal
    return result if result > 0.0 else integralFloorVal


def parametricHistFindBin(N_bins: Int, bins: ConstPtr, x: Double) -> Int:
    """Search for the bin."""
    if x < bins[0] or x >= bins[N_bins]:
        return -1

    for i in range(N_bins):
        if x >= bins[i] and x < bins[i + 1]:
            return i
    return -1


verbatim("handwritten.h")


def parametricHistMorphScale(
    parVal: Double,
    nMorphs: Int,
    morphCoeffs: ConstPtr,
    morphDiffs: ConstPtr,
    morphSums: ConstPtr,
    smoothRegion: Double,
) -> Double_t:
    morphScale: Double = 1.0
    if morphDiffs is nullptr or morphSums is nullptr:
        return morphScale
    for i in range(nMorphs):
        coeff: Double = morphCoeffs[i]
        a: Double = 0.5 * coeff
        b: Double = smoothStepFunc(coeff, smoothRegion)
        morphScale *= 1 + (1.0 / parVal) * a * (morphDiffs[i] + b * morphSums[i])
    return morphScale


def parametricHistEvaluate(
    bin_i: Int,
    parVals: ConstPtr,
    bins: ConstPtr,
    N_bins: Int,
    morphCoeffs: ConstPtr,
    nMorphs: Int,
    morphDiffs: ConstPtr,
    morphSums: ConstPtr,
    widths: ConstPtr,
    smoothRegion: Double,
) -> Double_t:
    """Morphing case: morphDiffs and morphSums are flattened arrays of size N_bins * nMorphs."""
    if bin_i < 0:
        return 0.0
    if morphCoeffs is not nullptr and nMorphs > 0:
        binMorphDiffs: ConstPtr = nullptr
        binMorphSums: ConstPtr = nullptr
        if morphDiffs is not nullptr:
            binMorphDiffs = offset(morphDiffs, bin_i * nMorphs)
        if morphSums is not nullptr:
            binMorphSums = offset(morphSums, bin_i * nMorphs)
        parVal: Double = parVals[bin_i]
        scale: Double = parametricHistMorphScale(
            parVal, nMorphs, morphCoeffs, binMorphDiffs, binMorphSums, smoothRegion
        )
        return (parVal * scale) / widths[bin_i]
    return parVals[bin_i] / widths[bin_i]


def parametricMorphFunction(
    j: Int,
    parVal: Double,
    hasMorphs: Bool,
    nMorphs: Int,
    morphCoeffs: ConstPtr,
    morphDiffs: ConstPtr,
    morphSums: ConstPtr,
    smoothRegion: Double,
) -> Double_t:
    """Applies all morphs one by one to the bin."""
    morphScale: Double = 1.0
    if not hasMorphs:
        return morphScale

    ndim: Int = nMorphs
    for i in range(ndim):
        x: Double = morphCoeffs[i]
        a: Double = 0.5 * x
        b: Double = smoothStepFunc(x, smoothRegion)
        morphScale *= 1 + (1.0 / parVal) * a * (morphDiffs[j * nMorphs + i] + b * morphSums[j * nMorphs + i])
    return morphScale


def parametricHistFullSum(
    parVals: ConstPtr,
    nBins: Int,
    hasMorphs: Bool,
    nMorphs: Int,
    morphCoeffs: ConstPtr,
    morphDiffs: ConstPtr,
    morphSums: ConstPtr,
    smoothRegion: Double,
) -> Double_t:
    """Applies the morphing to each bin, as in RooParametricHist::evaluate."""
    sum: Double = 0
    for i in range(nBins):
        thisVal: Double = parVals[i]
        if hasMorphs:
            thisVal *= parametricMorphFunction(
                i, thisVal, hasMorphs, nMorphs, morphCoeffs, morphDiffs, morphSums, smoothRegion
            )
        sum += thisVal
    return sum


def parametricHistIntegral(
    parVals: ConstPtr,
    bins: ConstPtr,
    N_bins: Int,
    morphCoeffs: ConstPtr,
    nMorphs: Int,
    morphDiffs: ConstPtr,
    morphSums: ConstPtr,
    widths: ConstPtr,
    smoothRegion: Double,
    rangeName: CStr,
    xmin: Double,
    xmax: Double,
) -> Double_t:
    """Without rangeName: the sum of the (maybe-morphed) bin values.

    With rangeName: the integral over [xmin, xmax], bin by bin. Per bin, in this order:
      bin fully in the integration domain;
      domain fully contained in this bin: the last bin by construction, returns sum / full sum;
      lower domain boundary in the bin;
      upper domain boundary in the bin: the last bin by construction, returns sum.
    """
    if rangeName is nullptr:
        return parametricHistFullSum(
            parVals, N_bins, morphCoeffs is not nullptr, nMorphs, morphCoeffs, morphDiffs, morphSums, smoothRegion
        )

    sum: Double = 0
    for i in range(1, N_bins + 1):
        binVal: Double = parVals[i - 1] / widths[i - 1]
        if morphCoeffs is not nullptr:
            binVal *= parametricMorphFunction(
                i - 1, parVals[i - 1], True, nMorphs, morphCoeffs, morphDiffs, morphSums, smoothRegion
            )

        if bins[i - 1] >= xmin and bins[i] <= xmax:
            sum += (bins[i] - bins[i - 1]) * binVal
        elif bins[i - 1] < xmin and bins[i] > xmax:
            sum += (xmax - xmin) * binVal
            fullSum: Double = parametricHistFullSum(
                parVals, N_bins, morphCoeffs is not nullptr, nMorphs, morphCoeffs, morphDiffs, morphSums, smoothRegion
            )
            return sum / fullSum
        elif bins[i - 1] < xmin and bins[i] <= xmax and bins[i] > xmin:
            sum += (bins[i] - xmin) * binVal
        elif bins[i - 1] >= xmin and bins[i] > xmax and bins[i - 1] < xmax:
            sum += (xmax - bins[i - 1]) * binVal
            return sum
    return sum
