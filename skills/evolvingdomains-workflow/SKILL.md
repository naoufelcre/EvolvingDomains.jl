---
name: evolvingdomains-workflow
description: Plan, assemble, and validate evolving-domain simulations using existing EvolvingDomains.jl and external numerical primitives. Use to manage scope, preserve user-selected methods, and diagnose numerical discrepancies without expanding into solver development.
---

# EvolvingDomains — Workflow

## Design philosophy

EvolvingDomains provides composable numerical primitives, not complete simulation solvers. The application owns the governing equations, numerical methods, coupling strategy and time integration.

Prefer concise simulation code that directly expresses the mathematical formulation.

## Workflow

Follow these steps in order.

### 1. Formulate

- Identify the governing equations, geometry, physical state, initial and boundary conditions.
- Establish the numerical formulation before implementing it.
- Decompose the problem into the required numerical operations.
- Respect numerical methods and primitives explicitly selected by the user.

### 2. Locate numerical primitives

Load the companion [EvolvingDomains skill](../evolvingdomains/SKILL.md) for package-specific guidance. For each required operation:

- Identify existing implementations in EvolvingDomains, external packages or user-provided code.
- Consult their documentation, source and examples.
- Verify their mathematical assumptions and actual interfaces.

If a required primitive cannot be located, ask the user for its source or preferred implementation. Continue independent work where possible.

**Do not develop a missing solver or substitute a user-selected method without authorization.**

Application-specific equations, constitutive laws, residual functions and interoperability code are expected.

### 3. Assemble the simulation

Express the numerical formulation directly through existing primitives.

A typical explicit simulation follows this conceptual structure:

```text
geometry = ...
state = ...
config = ...

function dynamics(config)
    # Application-specific physical problem
    return rates
end

while time < final_time
    rates = dynamics(config)
    velocity = velocity_from_rates(rates, config)

    geometry = evolve_geometry(geometry, velocity, dt)
    state = evolve_state(state, geometry, velocity, rates, dt)

    config = update_config(...)
end
```

The example illustrates explicit coupling, not a prescribed update sequence. Adapt the ordering and frequency of numerical operations to the requested temporal coupling strategy. An implicit solver for an individual physical process does not imply implicit coupling between processes. When iterative coupling is used, distinguish trial configurations within a timestep from accepted configurations that advance physical time. Do not select a coupling algorithm on behalf of the user when the requested formulation is ambiguous.

This is illustrative pseudocode, not a prescribed API.

Use the coupling strategy appropriate to the problem, including explicit splitting, predictor–corrector, iterative or implicit coupling. The companion skill's explicit examples do not override the user's coupling choice.

Prefer direct numerical operations over unnecessary wrappers, abstractions and configuration machinery. Introduce complexity only when justified by the mathematical problem.

### 4. Verify numerical usage

Before running the complete simulation, check:

- Spatial resolution and timestep restrictions.
- Boundary conditions and field representations.
- Compatibility between numerical primitives.
- Conservation and consistency requirements.
- Whether operations such as reinitialization, velocity extension or geometric filtering are appropriate.

Do not apply numerical treatments indiscriminately.

### 5. Validate and diagnose

Use the following feedback loop:

1. Execute a small, independently verifiable test.
2. Compare against an analytical or independently established reference.
3. Investigate discrepancies through targeted experiments.
4. Correct the formulation or implementation.
5. Repeat before increasing simulation complexity.

Distinguish between failures of:

- A numerical primitive's implementation.
- The usage or selection of numerical primitives.
- The numerical coupling strategy.
- An external solver.
- The physical formulation or reference data.

A correctly implemented primitive may be unsuitable for a particular problem. Poor simulation accuracy alone does not establish a defect in EvolvingDomains.

## Scope constraints

- Do not modify EvolvingDomains without authorization.
- Do not turn a simulation task into a solver development project.
- Do not invent APIs, numerical methods or reference results.
- Do not silently change the mathematical problem to accommodate available tools.
- Do not let a missing numerical primitive block unrelated work.

## Completion checklist

- The mathematical problem is faithfully represented.
- Existing numerical primitives are reused appropriately.
- Numerical choices and assumptions are documented.
- The simulation code is concise and readable.
- Numerical results are independently assessed.
- Missing capabilities and unresolved discrepancies are reported.
