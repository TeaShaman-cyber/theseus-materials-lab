"""Independent residual correction with a shared approximate-operator scheduler."""
from refinement import pcg_steps
from residual_reuse import hybrid_steps, refine_reuse_steps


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


def solve_hybrid_pair(b, diagonal, direction, apply, tol, maxiter, operator_norm):
    """Co-schedule same-kind requests, preserving independent solver state."""
    if not all(len(x)==2 for x in (b,diagonal,operator_norm)):
        raise ValueError('exactly two independent problems required')
    steps = [hybrid_steps(b[i],diagonal[i],tol,maxiter,operator_norm[i]) for i in range(2)]
    results = [None,None]
    pending = {}
    counts = {kind:{1:0,2:0} for kind in ('exact','direction')}
    for i,step in enumerate(steps):
        try:
            pending[i] = next(step)
        except StopIteration as done:
            results[i] = done.value
    while pending:
        # Prioritize exact work when channels are at different phases.
        kind = 'exact' if any(k=='exact' for k,_ in pending.values()) else 'direction'
        active = {i:x for i,(k,x) in pending.items() if k==kind}
        counts[kind][len(active)] += 1
        evaluated = (apply if kind=='exact' else direction)(active)
        if evaluated.keys()!=active.keys():
            raise ValueError('batch must preserve active channel identities')
        for i in active:
            try:
                pending[i] = steps[i].send(evaluated[i])
            except StopIteration as done:
                results[i] = done.value
                del pending[i]
    return results,counts
