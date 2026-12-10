"""Independent residual correction with a shared approximate-operator scheduler."""
from refinement import pcg_steps
from residual_reuse import refine_reuse_steps


def solve_pair(b, apply, diagonal, direction, tol, maxiter, operator_norm):
    """Batch only direction requests; never share residuals or acceptance state."""
    if not all(len(x) == 2 for x in (b,apply,diagonal,operator_norm)):
        raise ValueError('exactly two independent problems required')
    steps = [refine_reuse_steps(b[i],apply[i],diagonal[i],tol,maxiter,operator_norm[i])
             for i in range(2)]
    return drive_pair(steps,direction)


def solve_pcg_pair(b, diagonal, apply, tol, maxiter):
    """Pack only independent FP64 operator requests, including residual refreshes."""
    if len(b)!=2 or len(diagonal)!=2:
        raise ValueError('exactly two independent problems required')
    steps = [pcg_steps(b[i],diagonal[i],tol,maxiter) for i in range(2)]
    return drive_pair(steps,apply)


def drive_pair(steps, evaluate):
    results = [None,None]
    active = {}
    counts = {1:0,2:0}
    for i,step in enumerate(steps):
        try:
            active[i] = next(step)
        except StopIteration as done:
            results[i] = done.value
    while active:
        counts[len(active)] += 1
        directions = evaluate(active)
        if directions.keys() != active.keys():
            raise ValueError('direction batch must preserve active channel identities')
        pending = {}
        for i,z in directions.items():
            try:
                pending[i] = steps[i].send(z)
            except StopIteration as done:
                results[i] = done.value
        active = pending
    return results, counts
