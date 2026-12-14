![EvolvingDomains concept](assets/logo.svg)

# EvolvingDomains

Julia library for composable and minimal orchestration of simulation components for writing evolving domain problems.

Its design aim for minimality and composability in the following sense:
- **Minimalism**: The package public API is centered around 3 structs that are basically just organized arrays. By doing so, we aim to have mathematical structures of package component clearly exposed.
- **Composable**: Because all that the package manipulate is bare-bones arrays, it's relatively easy to use the package as the orchestrator between different solvers. We provide a shared representation, but you can (and should) compose with methods of your choice.

($\blacktriangle$) - [Documentation](https://www.ljll.fr/~cresson/)

## Overview

Let $d=2$ or $3$ and $\mathcal{O} \subset \mathbb{R}^d$. Our aim is to solve problems of the form

$$\begin{align}
	\frac{d}{dt}S(t) = \mathcal{G}(t,S(t)),
\end{align}$$

where for all $t$ in $[0,T]$: $S(t) = (\Omega(t),s(t))$ with $\Omega(t) \subset \mathcal{O}$ is the **evolving domain** and $s(t,\mathbf{x}) \in \mathcal{B}(\Omega(t))$ is a **state function**. We assume that $\Omega(t)$ can be described as the sub-zero level-set of a function $\phi:\mathcal{O}\to \mathbb{R}$ : $\Omega(t) = \{ \mathbf{x} \in \mathcal{O}, \phi(t,\mathbf{x}) < 0 \}$.

### Basic types

The library is organized around the following three types:

```julia
Grid{D,T}(axes::NTuple{D,Vector{T}}) # a D-dimensional grid

Discretization{D,T} # a dictionnary of named grids

Field{T,N,D} # N-dimensional nodal values on a discretization.
```
Schematically, those are nested structures.

![discretization](assets/typesDark.gif)

### Typical structure of a program

A program written using `EvolvingDomains.jl` take the following form:

```julia
# Initialization
geometry = Field(grid, initial_levelset)
state    = Field(grid, initial_state)

config = (; geometry, state, parameters, time = 0.0)

function dynamics(config)
    # May involve external PDE solvers, geometric operators,
    # constitutive laws, constraints, or prescribed forcing.
    return rates
end

# Explicit simulation loop
while config.time < final_time

    rates = dynamics(config)
    velocity = velocityFromRates(rates, config)

    geometry = eulerianTransport(config.geometry, velocity, dt)
    
    state = lagrangianTransport(config.state, velocity, dt)  # optional
    state = evolve_state(state, geometry, rates, dt)        # optional
    
    config = update(config; geometry, state, time = config.time + dt)
end
```

Examples of programs can be found in the [examples](https://www.ljll.fr/~cresson/) section of the documentation.

### Figure-generation script

[`assets/hollywoodMakeUp.py`](assets/hollywoodMakeUp.py) is a standalone SVG renderer for 2D Cartesian fields, not part of the Julia package. Run `python3 assets/hollywoodMakeUp.py --demo -o field.svg` for an analytic transported-circle example, not a numerical WENO5 result. By default the script reconstructs the contour itself rather than calling `EvolvingDomains.cut`.

To animate your own simulation from Julia, include [`assets/hollywoodMakeUp.jl`](assets/hollywoodMakeUp.jl) from the repository root. It uses Python 3.9+ on `PATH` (`python3`, standard library only).

```julia
include("assets/hollywoodMakeUp.jl")
frames = [hollywoodFrame(geometry)]
# During the simulation, save snapshots with push!(frames, hollywoodFrame(geometry)).
hollywoodAnimate(frames, "evolution.svg"; theme=:light, fps=25)
```

### Working with LLMs coding agents

We think verifiability of LLMs generated code is critical. To this end we provide two [Agent Skill](https://agentskills.io/home) for guiding LLMs toward this program structure and making their output checkable. 

- [`skills/evolvingdomains/SKILL.md`](skills/evolvingdomains/SKILL.md) Is a general purpose overview of the library.

- [`skills/evolvingdomains-workflow/SKILL.md`](skills/evolvingdomains-workflow/SKILL.md) is more specialized: it guides agents through formulation, primitive selection, assembly, verification, and validation without taking on solver development. (Many agents tends to try build a solver from scratch behind your back from our experience).

The skills were tested using agents running in the [Pi coding agent](https://pi.dev) running [Deepseek V4.1-1017 flash](
https://doi.org/10.48550/arXiv.2609.19969). Broader coverage of harnesses-model would be needed and any feedback in that direction would be greatly appreciated !

## Composable 

Interfaces with the following libraries were tested: 

- [`FiniteDiffWENO5.jl`](https://github.com/JuliaGeodynamics/FiniteDiffWENO5.jl): For transport primitives.
- [`Trixi.jl`](https://trixi-framework.org): For transport primitives.
- [`Ferrite.jl`](https://ferrite-fem.github.io/Ferrite.jl/stable/): computing rates from config
- [`Gridap.jl`](https://gridap.github.io/Gridap.jl/stable/): computing rates from config
- [FreeFem++](https://freefem.org): computing rates from config

See the [examples](https://www.ljll.fr/~cresson/) section of the documentation.

## Acknowledgments 

- The cut cells primitives stems from binaries of the library [CutCells](https://github.com/sclaus2/cutcells) ! 

- The [Interface benchmarks](https://github.com/sclaus2/cutcells) collection ! Really helped improve the library testing. 
