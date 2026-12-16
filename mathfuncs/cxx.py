"""Type names and helpers of the Python subset: plain aliases in Python, C++ types in py2cpp.TYPES."""

Double = Double_t = float
Int = Int_t = SizeT = int
Bool = bool
ConstPtr = Ptr = CStr = object  # numpy float64 arrays (str for CStr), or None for nullptr

nullptr = None


def offset(p, k):
    """Pointer offset: `p + k` in C++, a view `p[k:]` of a numpy array in Python."""
    return p[k:]


def verbatim(path):
    """Insert the C++ file `path`, relative to the Python source, here in the generated header; no effect in Python."""
