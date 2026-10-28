"""One-parameter real BVP branch traces with bounded retention."""
from build_reference import entry
GUIDE=dict(name='numeric-continuation',title='Boundary-value continuation',
 summary='Follow an ordered real machine BVP solution family through parameter turning points.',
 sections=[('Continuation',['continue_bvp','BVPBranch','BVPBranchPoint','BVPContinuationAttempt'])])
SETUP='''import numpy as np
from wolfsymb import solve_bvp, continue_bvp, BVPBranch, BVPBranchPoint, BVPContinuationAttempt
mesh=np.linspace(0.,1.,20)
rhs=lambda x,y,p: np.zeros_like(y)
bc=lambda a,b,p: a-np.array([p])
first=solve_bvp(lambda x,y:rhs(x,y,0.),lambda a,b:bc(a,b,0.),mesh,np.zeros((1,20)))
second=solve_bvp(lambda x,y:rhs(x,y,.1),lambda a,b:bc(a,b,.1),mesh,np.full((1,20),.1))
branch=continue_bvp(rhs,bc,(0.,first),(.1,second),steps=3,branch_id='constant-family')'''
CREDIT='Authored secant pseudo-arclength construction following Keller, Lectures on Numerical Methods in Bifurcation Problems (1988), with norm and step-control design informed by [Romain Veltz and BifurcationKit contributors](https://bifurcationkit.github.io/BifurcationKitDocs.jl/dev/PALC/). SciPy supplies collocation through solve_bvp. No BifurcationKit/AUTO code or runtime dependency is included. [Delivery report and evidence](../development/physics-n4b-continuation.md).'
ENTRIES=[entry('continue_bvp',[
 ('continue_bvp(rhs, boundary, first, second, *, steps=40, step_size=.1, min_step=1e-4, max_step=.25, max_retries=8, tolerance=1e-6, max_nodes=1000, max_calls=100000, max_storage_bytes=16777216, state_scale=None, parameter_scale=1., state_weight=.5, correction_limit=.5, rhs_jacobian=None, boundary_jacobian=None, branch_id=None)',
  'Trace a one-parameter real machine BVP family using two converged seeds.')],setup=SETUP,guides=['numeric-continuation'],related=['BVPBranch','solve_bvp','BVPSolution'],
 details=[
  'Each seed is (scalar_parameter, BVPSolution). Both must be converged machine solutions on the same domain with the same physical state dimension. They are copied and checked against the supplied RHS and boundary conditions. Reverse their order to reverse direction. Two accepted branch points can seed another trace.',
  'rhs(x,y,p) returns (n,m); boundary(ya,yb,p) returns (n,). Here p is a scalar, unlike solve_bvp\'s parameter vector. RHS Jacobian returns (df_dy[n,n,m],df_dp[n,m]); boundary Jacobian returns (dB_dya[n,n],dB_dyb[n,n],dB_dp[n]). Missing Jacobians use finite differences. Additional free parameters are unsupported.',
  'The metric is state_weight/(n*(b-a))*integral(sum((dy/state_scale)**2)) + (1-state_weight)*(dp/parameter_scale)**2. A secant predictor and auxiliary integral state impose the arclength hyperplane. Separate four-point Gauss integration checks that constraint on the union of spline partitions.',
  'Accepted corrections pass solve_bvp residual checks, an absolute arclength residual <= tolerance, and a predictor-correction norm <= correction_limit*step_size. Rejections halve the step. Small successful corrections may increase it up to max_step; larger accepted corrections reduce it down to min_step.',
  'completed means all requested steps were accepted, not that the entire branch was found. Limit exits return only accepted points and diagnostic attempts; failed candidates are discarded. User callback errors and explicit abort requests propagate.',
  'max_calls counts user callback batches including seed audits and rejected attempts. max_storage_bytes bounds retained mesh/value/spline array bytes, not peak process memory. Temporary corrector data and a two-batch reference cache are bounded separately by max_nodes and the collocation array limits. At most 256 steps and 16 retries per step are permitted.',
  'branch_id identifies this ordered trace. turning_intervals bracket sampled changes in parameter direction and are not certified folds. No branch switching, exhaustive discovery, stability classification, bifurcation refinement, MP solve or live iteration controls are provided.',
 ],options={
  'steps':'Number of new accepted points requested, 0..256; seeds are additional.',
  'step_size':'Initial positive arclength step in the scaled metric.',
  'min_step':'Smallest allowed step; rejection below it ends the trace.',
  'max_step':'Largest allowed adaptive step.',
  'max_retries':'Maximum retries after a rejected correction at one branch point, 0..16.',
  'tolerance':'Residual and arclength tolerance, at least 1e-12; not a solution-error bound.',
  'max_nodes':'Per-corrector mesh cap, 2..10000, also subject to augmented Jacobian size limits.',
  'max_calls':'Total user callback batch cap, 1..1000000.',
  'max_storage_bytes':'Retained numerical array byte cap, at most 64 MiB; seeds must fit.',
  'state_scale':'Positive scale vector of length n; defaults to ones.',
  'parameter_scale':'Positive scalar scale for the continuation parameter.',
  'state_weight':'Strictly between 0 and 1; weights state versus parameter in the metric.',
  'correction_limit':'Positive maximum correction/step ratio, at most 1; defaults to 0.5.',
  'rhs_jacobian':'Optional state and scalar-parameter derivatives of RHS.',
  'boundary_jacobian':'Optional endpoint and scalar-parameter derivatives of boundary equations.',
  'branch_id':'Trace identifier, 1..128 characters; defaults to a fresh UUID.',
 },returns='BVPBranch containing accepted BVPBranchPoint records, bounded attempt diagnostics and an explicit completion reason.',
 trust='Residual-checked machine branch trace; neither uniqueness nor a fold certificate.',
 examples={'Basic examples':['branch.completed, len(branch.points), branch.branch_id','round(branch.points[-1].parameter,8)'],
           'Possible issues':['branch.certified, branch.turning_intervals']},algorithms=CREDIT),
 entry('BVPBranch',[('BVPBranch','The bounded result of continue_bvp; obtain it from a trace.')],setup=SETUP,guides=['numeric-continuation'],related=['continue_bvp','BVPBranchPoint','BVPContinuationAttempt'],
 details=['points and attempts are tuples of frozen records. Each contained BVPSolution is independently owned but remains mutable; changing it changes that result. Seed inputs are not shared.',
  'completed, reason and requested_steps distinguish completion from callback_limit, storage_limit, minimum_step, retry_limit or degenerate_secant. A very early callback limit may return no points. Seeds failing residual checks raise NumericalPrecisionError.',
  'callback_calls counts user callback batches; stored_array_bytes sums retained numerical arrays. turning_intervals stores inclusive point-index pairs around sampled parameter-direction changes. A branch_id is a trace label, not a uniqueness proof.'],
 examples={'Basic examples':['isinstance(branch,BVPBranch), branch.reason','branch.callback_calls > 0, branch.stored_array_bytes > 0']},algorithms=CREDIT),
 entry('BVPBranchPoint',[('BVPBranchPoint','One accepted solution in an ordered continuation trace.')],setup=SETUP,guides=['numeric-continuation'],related=['BVPBranch','BVPSolution'],
 details=['index and parameter identify the point within its branch. solution is the physical-state BVPSolution, with the auxiliary integral removed. Parameter values are always available on the point; initial seeds can have empty solution.parameters.',
  'arclength is cumulative weighted chord length, not an exact curve-length integral. step_size is the requested hyperplane step. correction_norm and arc_residual are zero for the seeds. tangent_parameter is the normalized incoming secant component, or None at the first seed.',
  'Corrected solutions retain conservative residual bounds from the augmented solve, including the integral state. These diagnostics do not certify physical solution error.'],examples={'Basic examples':['branch.points[-1].index, branch.points[-1].solution.sample([0.,1.]).shape']},algorithms=CREDIT),
 entry('BVPContinuationAttempt',[('BVPContinuationAttempt','Compact diagnostic for an accepted or rejected corrector attempt.')],setup=SETUP,guides=['numeric-continuation'],related=['BVPBranch'],
 details=['index is the proposed next point index; retries share it. step_size, accepted, reason, iterations, nodes, correction_norm and arc_residual describe the attempt without retaining a failed candidate.',
 'When interrupted before the backend returns, iterations/nodes are 0 and correction/arc metrics are None; these mean unavailable diagnostics, not evidence that no work occurred.'],examples={'Basic examples':['branch.attempts[0].accepted, branch.attempts[0].reason']},algorithms=CREDIT)
]
