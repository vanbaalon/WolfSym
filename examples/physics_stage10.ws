# Homogeneous coupled equations object result rather than replacement rules.
s := dsolveLinear({diff[x](f(x)) = g(x), diff[x](g(x)) = -f(x), f(0) = 1, g(0) = 0}, {f(x),g(x)}, x)
linearSystemValue(s,1/3,30)
b := dsolveLinear({diff[x](f(x)) = g(x)/x, diff[x](g(x)) = 0}, {f(x),g(x)}, x)
linearSystemSeries(b,0,4)
