# Core WolfSymb scripts generate the same offline figures as Python.
# wolfsymb run --figures examples/graphics_script.ws
"Native expression plots, with no kernel required to view the result."
f := plot(sin(x), list(x, -6, 6), "title" -> "Sine from a core script")
f
surface := plot3d(sin(x)*cos(y), list(x,-3,3), list(y,-3,3), "resolution" -> 20)
field := densityPlot(sin(x*y), list(x,-3,3), list(y,-3,3))
contours := contourPlot(x^2+y^2, list(x,-3,3), list(y,-3,3))
special := samplePlot(besselJ(0,x), list(x,0,20), "samples" -> 129)
enclosure := enclosurePlot(sin(x), list(x,0,6), "cells" -> 24)
# A range binder shadows an existing script value only inside its expression.
u := 17
scoped := plot[u : -3 .. 3](sin(u))
check(u = 17)

# Native parameter controls and composition also work inside a script.
interactive := plot(sin(a*x), list(x,-6,6), "parameters" -> list(a -> slider(1/5,3,1)))
combined := gridPlot(list(list(f,interactive)))
