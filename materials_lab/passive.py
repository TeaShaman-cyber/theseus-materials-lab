"""Capacity-weighted reversible graph model for passive thermal transport."""
from math import isfinite, sqrt


def _validated_capacities(capacities):
    try:
        values = tuple(capacities)
    except TypeError as exc:
        raise ValueError("at least two finite positive heat capacities required") from exc
    if len(values) < 2 or not all(isfinite(value) and value > 0 for value in values):
        raise ValueError("at least two finite positive heat capacities required")
    return values


def _validated_edges(node_count, conductances):
    edges = []
    try:
        iterator = iter(conductances)
    except TypeError as exc:
        raise ValueError("conductance edges must be iterable") from exc
    for edge in iterator:
        try:
            edge = tuple(edge)
        except TypeError as exc:
            raise ValueError("each conductance must be (source, target, value)") from exc
        if len(edge) != 3:
            raise ValueError("each conductance must be (source, target, value)")
        source, target, conductance = edge
        if (not isinstance(source, int) or not isinstance(target, int)
                or source == target or min(source, target) < 0
                or max(source, target) >= node_count):
            raise ValueError("conductance edge has invalid node indices")
        if not isfinite(conductance) or conductance < 0:
            raise ValueError("finite nonnegative conductance required")
        edges.append((source, target, conductance))
    return tuple(edges)


def _validated_values(values, node_count):
    try:
        result = tuple(values)
    except TypeError as exc:
        raise ValueError("one finite value per graph node required") from exc
    if len(result) != node_count or not all(isfinite(value) for value in result):
        raise ValueError("one finite value per graph node required")
    return result


def passive_stationary_weights(capacities):
    """Return the normalized reversible measure πᵢ=Cᵢ/ΣⱼCⱼ."""
    values = _validated_capacities(capacities)
    total = sum(values)
    if not isfinite(total):
        raise ValueError("total heat capacity exceeds finite numeric range")
    weights = tuple(value / total for value in values)
    if not all(isfinite(weight) and weight > 0 for weight in weights):
        raise ValueError("normalized heat-capacity weights are not numerically resolvable")
    return weights


def passive_generator(capacities, conductances):
    """Build Qᵢⱼ=Gᵢⱼ/Cᵢ with zero row sums and πᵢQᵢⱼ=πⱼQⱼᵢ."""
    values = _validated_capacities(capacities)
    edges = _validated_edges(len(values), conductances)
    matrix = [[0.0 for _ in values] for _ in values]
    for source, target, conductance in edges:
        matrix[source][target] += conductance / values[source]
        matrix[source][source] -= conductance / values[source]
        matrix[target][source] += conductance / values[target]
        matrix[target][target] -= conductance / values[target]
    result = tuple(tuple(row) for row in matrix)
    if not all(isfinite(value) for row in result for value in row):
        raise ValueError("generator exceeds finite numeric range")
    return result


def passive_uniformized_kernel(capacities, conductances):
    """Return a row-stochastic reversible P=I+τQ and its positive step τ (s)."""
    values = _validated_capacities(capacities)
    generator = passive_generator(values, conductances)
    max_exit = max(-generator[i][i] for i in range(len(values)))
    step = 1.0 / max(1.0, max_exit)
    matrix = tuple(tuple((1.0 if i == j else 0.0) + step * generator[i][j]
                         for j in range(len(values)))
                   for i in range(len(values)))
    if not all(isfinite(value) and value >= 0 for row in matrix for value in row):
        raise ValueError("uniformized kernel exceeds finite nonnegative range")
    return matrix, step


def passive_symmetric_kernel(capacities, conductances):
    """Return Aᵢⱼ=sqrt(PᵢⱼPⱼᵢ), with positive eigenvector sqrt(π), eigenvalue 1."""
    values = _validated_capacities(capacities)
    kernel, step = passive_uniformized_kernel(values, conductances)
    stationary = passive_stationary_weights(values)
    roots = tuple(sqrt(weight) for weight in stationary)
    matrix = tuple(tuple(roots[i] * kernel[i][j] / roots[j]
                         for j in range(len(values)))
                   for i in range(len(values)))
    if not all(isfinite(value) for row in matrix for value in row):
        raise ValueError("symmetric kernel exceeds finite numeric range")
    return matrix, step


def passive_symmetric_generator(capacities, conductances):
    """Return S=diag(sqrt(π)) Q diag(1/sqrt(π)), a symmetric generator."""
    values = _validated_capacities(capacities)
    generator = passive_generator(values, conductances)
    stationary = passive_stationary_weights(values)
    roots = tuple(sqrt(weight) for weight in stationary)
    matrix = tuple(tuple(roots[i] * generator[i][j] / roots[j]
                         for j in range(len(values)))
                   for i in range(len(values)))
    if not all(isfinite(value) for row in matrix for value in row):
        raise ValueError("symmetric generator exceeds finite numeric range")
    return matrix


def passive_heat_flows(temperatures, conductances):
    """Return internal node heat rates (W), conserving energy up to rounding."""
    values = tuple(temperatures)
    if len(values) < 2 or not all(isfinite(value) for value in values):
        raise ValueError("at least two finite node temperatures required")
    edges = _validated_edges(len(values), conductances)
    flows = [0.0 for _ in values]
    for source, target, conductance in edges:
        flow = conductance * (values[target] - values[source])
        flows[source] += flow
        flows[target] -= flow
    if not all(isfinite(flow) for flow in flows):
        raise ValueError("heat flow exceeds finite numeric range")
    return tuple(flows)


def passive_temperature_rates(temperatures, capacities, conductances):
    """Return dT/dt for an isolated passive graph, in K/s."""
    values = _validated_capacities(capacities)
    temperatures = _validated_values(temperatures, len(values))
    flows = passive_heat_flows(temperatures, conductances)
    rates = tuple(flow / capacity for flow, capacity in zip(flows, values))
    if not all(isfinite(rate) for rate in rates):
        raise ValueError("temperature rate exceeds finite numeric range")
    return rates


def passive_variance_dissipation(temperatures, capacities, conductances):
    """Return d/dt[Σ Cᵢ(Tᵢ-T̄)²/2] = -Σ_edges Gᵢⱼ(Tᵢ-Tⱼ)²."""
    values = _validated_capacities(capacities)
    temperatures = _validated_values(temperatures, len(values))
    edges = _validated_edges(len(values), conductances)
    result = -sum(conductance * (temperatures[i] - temperatures[j])
                  * (temperatures[i] - temperatures[j])
                  for i, j, conductance in edges)
    if not isfinite(result):
        raise ValueError("variance dissipation exceeds finite numeric range")
    return result


def passive_dirichlet_form(values, capacities, conductances):
    """Return the normalized reversible Dirichlet energy for node values."""
    capacities = _validated_capacities(capacities)
    values = _validated_values(values, len(capacities))
    dissipation = passive_variance_dissipation(values, capacities, conductances)
    total = sum(capacities)
    result = -dissipation / total
    if not isfinite(total) or not isfinite(result):
        raise ValueError("Dirichlet form exceeds finite numeric range")
    return result


def passive_entropy_production(temperatures, conductances):
    """Return Σ_edges Gᵢⱼ(Tᵢ-Tⱼ)²/(TᵢTⱼ), in W/K."""
    values = tuple(temperatures)
    if len(values) < 2 or not all(isfinite(value) and value > 0 for value in values):
        raise ValueError("at least two finite positive absolute temperatures required")
    edges = _validated_edges(len(values), conductances)
    result = sum(conductance * (values[i] - values[j])
                 * (values[i] - values[j]) / (values[i] * values[j])
                 for i, j, conductance in edges)
    if not isfinite(result):
        raise ValueError("entropy production exceeds finite numeric range")
    return result
