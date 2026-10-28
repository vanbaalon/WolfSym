"""Matrix numerical script adapters; exact existing operations keep their semantics."""
from .. import api
from ..errors import UnsupportedDomainError, NumericalPrecisionError
from .spectra import eigensystem, eigenvalues, matrix_exp, numerical_rank
from .values import NumericArray, NumericValue


def _matrix_data(value):
    if isinstance(value,NumericArray):
        n,m=value.shape
        return [list(value.values[i*m:(i+1)*m]) for i in range(n)]
    if hasattr(value,'tolist'):return value.tolist()
    return value


def _pencil(a):
    if isinstance(a,list) and len(a)==2 and isinstance(a[0],list) and a[0] and isinstance(a[0][0],list):return a[0],a[1]
    return a,None


def _spectral(a,digits=None,k=None,kind='system'):
    a,b=_pencil(a)
    if digits is None:
        from .spectra import _rows
        if _rows(a,2)[1] and (b is None or _rows(b,2)[1]):
            if kind=='values' and b is None and k is None:return list(eigenvalues(a))
            if b is None and k is None:   # exact eigenvectors as Mathematica (rows), matrices.exact_eigensystem
                from ..matrices import exact_eigensystem
                values,vectors=exact_eigensystem(a)
                return vectors if kind=='vectors' else [values,vectors]
            raise UnsupportedDomainError('exact pencils and partial spectra are unsupported; use N[Eigensystem[...], digits] or numericEigensystem')
        digits=15
    opts={}
    if k is not None:
        k=int(str(k))
        if not k:raise ValueError('number of eigenpairs must be nonzero')
        opts=dict(k=abs(k),which='LM' if k>0 else 'SM')
    result=eigensystem(a,b,digits=int(str(digits)),**opts)
    if not result.complete:raise NumericalPrecisionError(result.reason)
    values=[v if v is not None else api.oo for v in result.values]
    if kind=='values':return values
    rows=_matrix_data(result.vectors)
    # WL/script eigenvectors are rows; Python SpectrumResult vectors are columns.
    vectors=[list(col) for col in zip(*rows)]
    if int(str(digits))<=15:
        from .values import approx
        vectors=[[approx(complex(x) if isinstance(x,complex) else float(x)) for x in row] for row in vectors]
    return vectors if kind=='vectors' else [values,vectors]


def script_matrix_exp(a,digits=None):
    out=matrix_exp(a,digits=None if digits is None else int(str(digits)))
    if hasattr(out,'tolist'):
        from .values import approx
        return [[approx(complex(x) if isinstance(x,complex) else float(x)) for x in row] for row in out.tolist()]
    return _matrix_data(out)

SCRIPT_FUNCTIONS={
 'eigenvalues':lambda a,k=None:_spectral(a,k=k,kind='values'),
 'eigenvectors':lambda a,k=None:_spectral(a,k=k,kind='vectors'),
 'eigensystem':lambda a,k=None:_spectral(a,k=k),
 'numericEigenvalues':lambda a,d=15,k=None:_spectral(a,d,k,'values'),
 'numericEigenvectors':lambda a,d=15,k=None:_spectral(a,d,k,'vectors'),
 'numericEigensystem':lambda a,d=15,k=None:_spectral(a,d,k),
 'matrixExp':script_matrix_exp,
 'numericMatrixExp':lambda a,d=15:script_matrix_exp(a,d),
 'numericalRank':lambda a,d=15,t=None:numerical_rank(a,digits=int(str(d)),tolerance=None if t is None else float(api.evaluate(t))),
}
