"""Separate arithmetic precision, residual tolerances, step tolerances and work budgets."""
from dataclasses import dataclass
from .values import context, scalar


@dataclass(frozen=True)
class NumericOptions:
    digits: int = 15
    atol: object = None
    rtol: object = None
    residual_atol: object = None
    residual_rtol: object = 0
    max_iterations: int = 100
    max_evaluations: int = 2000

    def __post_init__(self):
        if not isinstance(self.digits,int) or isinstance(self.digits,bool) or not 2 <= self.digits <= 10000:
            raise ValueError('digits must be an integer from 2 to 10000')
        for n in ('max_iterations','max_evaluations'):
            if not isinstance(getattr(self,n),int) or isinstance(getattr(self,n),bool) or getattr(self,n)<1:
                raise ValueError(n+' must be a positive integer')
        self.tolerances(context(self.digits,shared=True))

    def tolerances(self, ctx):
        default=ctx.mpf(10)**(-max(1,self.digits-3))
        result=[default if v is None else scalar(v,ctx) for v in
                (self.atol,self.rtol,self.residual_atol,self.residual_rtol)]
        if any(ctx.im(v)!=0 or not ctx.isfinite(v) or v<0 for v in result):
            raise ValueError('tolerances must be finite nonnegative real values')
        if result[0]==result[1]==0 or result[2]==result[3]==0:
            raise ValueError('step and residual tests each require a positive tolerance')
        return result
