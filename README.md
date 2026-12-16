# Benchmarks for the “Developments in Combine” talk at CHEP 2026

Code to reproduce the results shown at [CHEP 26](https://indico.cern.ch/event/1471803/contributions/6968206/)

## Setup

We use Combine version `v10.6.0` paired with ROOT from the LCG `dev3` release. The benchmarks were run on a machine with two Intel Xeon Gold 6240 CPUs and 187 GB of RAM running Rocky Linux 9.7. First, setup LCG:

```bash
$ LCG_RELEASE=dev3/latest
$ LCG_PATH=/cvmfs/sft.cern.ch/lcg/views/$LCG_RELEASE/x86_64-el9-gcc13-opt
$ source $LCG_PATH/setup.sh
$ source $LCG_PATH/bin/thisroot.sh
$ echo "Using ROOT: $(root-config --git-revision)"
Using ROOT: dfeb8f8e
```

then Combine:

```bash
$ git -c advice.detachedHead=false clone --depth 1 --branch v10.6.0 https://github.com/cms-analysis/HiggsAnalysis-CombinedLimit.git HiggsAnalysis/CombinedLimit
$ cd HiggsAnalysis/CombinedLimit
$ git grep -l '\.removeRange(' -- '*.py' | xargs sed -i 's/\(\S\+\)\.removeRange(\([^)]*\))/\1.removeMin(\2); \1.removeMax(\2)/g'
$ git grep -l -e '->removeRange()' -- '*.cc' | xargs sed -i 's/\([[:alnum:]_>]\+\)->removeRange();/\1->removeMin(); \1->removeMax();/g' # Hack to fix removeRange() deprecation
$ mkdir build
$ cd build
$ cmake ..
$ cmake --build . -j8
$ cd ..
$ export PATH=$PWD/build/bin:$PATH
$ export LD_LIBRARY_PATH=$PWD/build/lib:$LD_LIBRARY_PATH
$ export PYTHONPATH=$PWD/build/python:$PYTHONPATH
$ ulimit -s unlimited
$ ctest --test-dir build/test --output-on-failure
Internal ctest changing into directory: /home/hep/tr1123/CHEP26/HiggsAnalysis/CombinedLimit/build/test
Test project /home/hep/tr1123/CHEP26/HiggsAnalysis/CombinedLimit/build/test
...
100% tests passed, 0 tests failed out of 38
```

Once everything is built, use `source setup.sh` in future for a faster setup.

## Benchmarks

We consider two backends for the benchmarks: the default `combine` backend and the RooFit automatic differentiation backend `codegen`. These can be set using the `--nllbackend` flag at fit time. At present we include the `RooParametricHist` benchmark, which uses the statistical model from [CMS-HIG-21-012](repository.cern/communities/cms-statistical-models/requests/6d16241a-a3f7-438b-b11a-d1202c620ee2). The benchmark can be run with

```bash
python benchmarkSingle.py --model RooParametricHist
```

Plots for the timing/memory information for HIG-21-018 can be produced with

```bash
python HIG-21-018_stats.py --step initialfit --dataset prefit_asimov postfit_asimov observed --models STXStoSMEFTRotatedExpanded STXSStage1p2RatioZZ K1 A1_5PD --metrics Elapsed --labels 'SMEFT (STXS interpretation)' 'STXS' 'Coupling modifiers ($\kappa$-framework)' 'Signal strengths (production and decay)'
```

## Generating CombineMathFuncs.h from Python

`mathfuncs/` holds combine's codegen math functions (`interface/CombineMathFuncs.h` of `v10.6.0`, namespace `RooFit::Detail::MathFuncs`) written once in a subset of Python, and a translator that generates the C++ header from them. The Python runs as Python, with numpy arrays as pointers. The generated header gives the same values and the same Clad gradients as the original, bit for bit; T3 below names the exception with Clad 2.3.

- `combine_math.py`: the 17 pure-math functions, with the names, arguments and operation order of the C++
- `handwritten.h`: the two functions that are not pure math (`opInterpolate` on `RooArgList`, the `std::vector` overload of `parametricHistFindBin`), inserted verbatim
- `cxx.py`: type annotations and helpers of the subset
- `py2cpp.py`: the translator (standard-library `ast` only)
- `CombineMathFuncs.h`: the generated header
- `test_mathfuncs.py`: the checks

The subset:

- arguments and return values annotated with `Double`, `Double_t`, `Int`, `Int_t`, `SizeT`, `Bool`, `ConstPtr` (`double const *`), `Ptr` (`double *`), `CStr` (`const char *`), or `-> None` (`void`)
- locals declared once with an annotation (`x: Double = ...`) and assigned plainly afterwards, with C++ block scope
- `if`/`elif`/`else`, `for i in range(a, b)`, `return` with a value (none in `-> None` functions), conditional expressions; conditions are bools, pointers are tested with `is nullptr` / `is not nullptr`
- `offset(p, k)` for `p + k`; `/` on two integers, `//`, `**` and `/=` are refused, and so is a floating-point value where an integer type is expected
- `abs`, `max`, `math.fabs`, `math.pow`, `math.sqrt`, `math.exp`, `math.log`; float literals written with `repr`
- docstrings become `///` comments; `verbatim("file.h")` inserts a C++ file at that place
- any other construct stops the translation with file:line

Commands, from the repository root:

```bash
python3 mathfuncs/py2cpp.py mathfuncs/combine_math.py -o mathfuncs/CombineMathFuncs.h          # generate
python3 mathfuncs/py2cpp.py mathfuncs/combine_math.py -o mathfuncs/CombineMathFuncs.h --check  # fails if out of date
python3 -m pytest mathfuncs/test_mathfuncs.py                                                    # checks
ruff check mathfuncs/
```

T1 and T2 need ROOT, combine's library and combine's unmodified header, T3 also Clad, and are skipped otherwise; T4 needs the header and clang-format. The header is `$COMBINE_MATHFUNCS_H`, else the one under `$CMSSW_BASE/src` or the repository root; a generated header found there is an error (after building combine with it as below, set `$COMBINE_MATHFUNCS_H`).

- T1: the Python against the generated C++ compiled without floating-point contraction: relative difference below 1e-14. Cases where the Python raises (division by zero, `math.log` or a fractional power of a number <= 0) are left out and counted. The difference to the default build, where the JIT may contract `a * b + c` to FMA, is reported.
- T2: the generated header against the original in one process: bit-identical values. Here and in T3, NaN equals NaN whatever its sign and payload.
- T3: Clad gradients of the generated against the original functions: bit-identical. With Clad 2.3 (ROOT 6.40), the cases where the original `parametricMorphFunction` runs with two or more morphs, also inside `parametricHistFullSum` and `parametricHistIntegral`, are left out of the identity; at least one of them must differ. Clad 2.3 does not store per loop iteration the variables of a declaration with two declarators (`double a = 0.5 * x, b = smoothStepFunc(x, smoothRegion);`), which the generated header declares one per statement.
- T3: Clad gradients of the generated functions against central finite differences of the same C++ functions, on the first cases of each function, with a relative tolerance plus round-off and curvature terms. Excluded: kinks (forward and backward differences disagree), non-finite values, `quadraticRegion` with a coefficient at `±quadraticRegion`, the integration bounds of `parametricHistIntegral` on a bin edge.
- T4: diff of the two headers after clang-format (a report).
- The committed header is up to date, `g++ -std=c++20 -fsyntax-only` accepts it, the translator refuses constructs outside the subset.

The checks run on ROOT 6.36 (`CMSSW_16_0_0`, which ships combine `v11.1.0`: its `CombineMathFuncs.h` is that of `v10.6.0` but for one comment) and ROOT 6.40 (combine `v10.6.0` built by the recipe above with `LCG_RELEASE=LCG_110a`, its header given by `$COMBINE_MATHFUNCS_H`).

To build combine with the generated header, run this in the recipe above after cloning combine and before `cmake`, from the repository root:

```bash
python3 mathfuncs/py2cpp.py mathfuncs/combine_math.py -o HiggsAnalysis/CombinedLimit/interface/CombineMathFuncs.h
```

Build results, combine `v10.6.0` with LCG_110a (ROOT 6.40.04; `v10.6.0` does not compile with the dev3 nightly of 2026-12, ROOT 6.43):

| | original header | generated header |
|---|---|---|
| ctest | 38/38 passed | 38/38 passed |
| `benchmarkSingle.py --model RooParametricHist`, initial fit (combine / codegen) | r = 9.374 / 9.392, FCN -238.6278436 / -238.6277784, 36 / 36 iterations | the same |
| `benchmarkSingle.py --model RooParametricHist`, 100-point scan (combine / codegen) | 98 / 101 entries in the limit tree | r and 2 deltaNLL bit-identical to the original header |
