"""Real machine collocation; deliberately separate from shooting and MP studies."""
from build_reference import entry
GUIDE=dict(name='numeric-bvp',title='Boundary-value collocation',
 summary='Real machine two-point problems, unknown parameters and independently sampled residuals.',
 sections=[('Collocation',['solve_bvp','BVPSolution'])])
SETUP='import numpy as np\nfrom wolfsymb import solve_bvp, BVPSolution\nmesh=np.linspace(0,1,20)\nrhs=lambda x,y:np.vstack((y[1],-np.ones(x.size)))\nboundary=lambda a,b:np.array([a[0],b[0]])\nsol=solve_bvp(rhs,boundary,mesh,np.zeros((2,mesh.size)))'
CREDIT='Uses the installed SciPy fourth-order solve_bvp collocation solver and cubic spline, with validation, limits and independent sampled residual checks added here. See [SciPy documentation](https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.solve_bvp.html), Kierzenka–Shampine (2001), Shampine–Muir–Xu (2006), and Ascher–Mattheij–Russell (1995). No upstream source is copied. [N4a report](../development/physics-n4a-collocation.md).'
ENTRIES=[
 entry('solve_bvp', [('solve_bvp(rhs, boundary, mesh, guess, *, parameters=None, rhs_jacobian=None, boundary_jacobian=None, tolerance=1e-6, boundary_tolerance=None, max_nodes=1000, max_calls=10000, digits=15, branch_label=None)', 'Solve a real machine two-point BVP by residual-controlled collocation.')],
  setup=SETUP,guides=['numeric-bvp'],related=['BVPSolution','shooting_solve','solve_ivp'],
  details=[
   'rhs(x,y[,p]) returns shape (n,m), boundary(ya,yb[,p]) returns (n+k,), with n states, m nodes, and k unknown constant parameters. Parameters are located from their initial guesses; no mode or branch completeness is claimed.',
   'Jacobians are optional. RHS derivatives have shapes (n,n,m), and (n,k,m) when parameters are present. Boundary derivatives have shapes (n+k,n), (n+k,n), and optionally (n+k,k). Missing derivatives use finite differences. All callback arrays are copied to protect solver state.',
   'Convergence requires backend success, boundary residual <= boundary_tolerance, backend RMS residual <= tolerance, and independent sampled scaled pointwise defect <= 5*tolerance. These are numerical diagnostics, not enclosures or solution error certificates.',
   'Only real float64/integer data and digits=15 are supported. Mesh must be strictly increasing; guess is state-by-node. No singular term, complex/MP solve, event handling, continuation or adaptive-iteration callback is exposed.',
   'max_calls bounds callback batches, max_nodes bounds adaptation, and conservative state/Jacobian array-size caps apply. These are not process-memory or wall-clock limits. Explicit abort_scope requests are checked between callbacks; time_limit does not impose a deadline on this Python/SciPy solve.',
   'A failed result may retain an approximate candidate. Ordinary evaluation refuses it; sample(...,allow_unconverged=True) is explicitly diagnostic. A callback-limit interruption can return no candidate. Callback exceptions propagate.',
  ],
  options={
   'parameters':'Initial vector of unknown constant parameters; None means no unknown parameters.',
   'rhs_jacobian':'Optional batched state and parameter derivative callback.',
   'boundary_jacobian':'Optional endpoint and parameter derivative callback.',
   'tolerance':'Scaled residual tolerance, finite and at least 1e-12; not a global error bound.',
   'boundary_tolerance':'Absolute residual tolerance for the supplied boundary equations; defaults to tolerance.',
   'max_nodes':'Maximum mesh nodes, up to 100000, further restricted by the array-size budget.',
   'max_calls':'Maximum combined RHS/boundary/Jacobian callback batches including the final audit.',
   'digits':'Only 15 is supported by this real machine backend.',
   'branch_label':'Optional user label, at most 128 characters. It does not establish branch identity.',
  },
  returns='BVPSolution with convergence status, parameter estimates, residual diagnostics, work counts and guarded dense evaluation.',
  trust='Residual-checked machine approximation; not certified.',
  examples={'Basic examples':['sol.converged, round(float(sol(0.5).values[0]), 12)', 'sol.sample([0.,0.5,1.]).shape'],
            'Possible issues':['sol.certified, sol.working_digits']},algorithms=CREDIT),
 entry('BVPSolution',[('BVPSolution','The result of solve_bvp; obtain it from a solve rather than constructing it directly.')],
  setup=SETUP,guides=['numeric-bvp'],related=['solve_bvp'],
  details=['sol(x) returns a NumericArray for one point; sol.sample(points,derivative=0|1) returns a machine array, state-by-point. No extrapolation or precision promotion is permitted.',
   'mesh and values return detached copies. parameters is a NumericArray. A failure has converged=False and a reason; has_candidate distinguishes a returned approximation from an interrupted solve with no retained candidate.',
   'boundary_residual, max_rms_residual, max_scaled_defect and defect_samples report the independent checks. callback_counts separates batched calls and sampled RHS points. branch_label is user metadata, not a proof. certified is always False.'],
  examples={'Basic examples':['isinstance(sol, BVPSolution), sol.has_candidate','sol.sample(0.5, derivative=1).shape']},algorithms=CREDIT)
]
