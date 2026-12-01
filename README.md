# Colebrook Equation Solver in Python using Didier Clamond's Algorithm

**Vectorized Python/NumPy implementation of Didier Clamond's published algorithm for solving the implicit Colebrook equation and calculating the Darcy-Weisbach friction factor for turbulent pipe flow.**

This repository is intended for **fluid mechanics, hydraulic engineering, district heating and cooling, water distribution, pipe-network modelling, pressure-loss calculations, and engineering education**.

> **Attribution:** The numerical algorithm implemented here was developed and published by **Didier Clamond**. This repository does **not** claim authorship of Clamond's algorithm. It provides a Python/NumPy implementation, vectorized input handling, validation, and engineering-oriented examples by **Hakan İbrahim Tol**.

[![ko-fi](https://ko-fi.com/img/githubbutton_sm.svg)](https://ko-fi.com/F2F01JB1KE)

## Overview

The Colebrook equation is one of the standard relationships used to determine the **Darcy-Weisbach friction factor** for turbulent flow in rough circular pipes. Because the friction factor appears implicitly on both sides of the equation, direct evaluation normally requires an iterative or transformed numerical solution.

Didier Clamond developed an efficient high-order iterative method for resolving the Colebrook equation. The method was published in *Industrial & Engineering Chemistry Research* in 2009, following a 2008 preprint [1].

This repository implements that algorithm in Python with NumPy support for both scalar and array inputs.

The core function is:

~~~python
f_clamond(R, K=0.0, iters=2)
~~~

where:

- **R** = Reynolds number;
- **K** = relative roughness, ε/D;
- **iters** = number of Clamond refinement iterations;
- returned **f** = Darcy-Weisbach friction factor.

## Scientific background

### Colebrook equation

For turbulent flow in a circular pipe, the Colebrook equation can be written as:

$$\frac{1}{\sqrt{f}}=-2\log_{10}\left(\frac{\varepsilon/D}{3.7}+\frac{2.51}{Re\sqrt{f}}\right)$$

where:

- **f** = Darcy-Weisbach friction factor;
- **Re** = Reynolds number;
- **ε** = absolute pipe roughness [m];
- **D** = inner pipe diameter [m];
- **ε/D** = relative roughness.

The equation is implicit because **f** appears both outside and inside the logarithm.

The relationship is associated with the classical work of Colebrook on turbulent pipe flow [2].

### Reynolds number

For a circular pipe:

$$Re=\frac{\rho vD}{\mu}$$

where:

- **ρ** = fluid density [kg/m³];
- **v** = mean fluid velocity [m/s];
- **D** = inner diameter [m];
- **μ** = dynamic viscosity [Pa·s].

The Colebrook equation is intended for turbulent pipe flow. The present implementation emits a warning when **Re < 2300**. The transition region should be treated with appropriate engineering judgement rather than interpreted as a sharply defined universal boundary.

### Relative roughness

Relative roughness is:

$$K=\frac{\varepsilon}{D}$$

It is dimensionless and represents the wall roughness relative to the hydraulic diameter.

## Didier Clamond's method

Clamond [1] reformulated the Colebrook problem into a numerically efficient iterative procedure that avoids applying a conventional generic root finder to the original implicit equation.

The algorithm uses a specially constructed transformed variable and high-order refinement. Clamond reported that two refinement iterations provide approximately double-precision accuracy for the intended numerical formulation [1].

The code in this repository follows that published numerical structure. The implementation adds:

- Python/NumPy syntax;
- vectorized scalar/array evaluation;
- NumPy broadcasting;
- input validation;
- warning behaviour for low Reynolds numbers;
- configurable iteration count;
- engineering examples for district-heating pipes.

These implementation features should be distinguished from the underlying numerical algorithm, which remains Clamond's work.

## Darcy-Weisbach pressure loss

Once the friction factor has been obtained, straight-pipe frictional pressure loss can be calculated from the Darcy-Weisbach equation:

$$\Delta p=f\frac{L}{D}\frac{\rho v^2}{2}$$

where:

- **Δp** = pressure loss [Pa];
- **L** = pipe length [m].

The corresponding pressure gradient is:

$$\frac{\Delta p}{L}=f\frac{\rho v^2}{2D}$$

This quantity is especially useful in district-heating pipe dimensioning and hydraulic-network calculations.

## Installation

Clone the repository:

~~~bash
git clone https://github.com/DrTol/colebrook-clamond-solver.git
cd colebrook-clamond-solver
~~~

Install the dependency:

~~~bash
python -m pip install -r requirements.txt
~~~

or directly:

~~~bash
python -m pip install numpy
~~~

## Basic usage

### Scalar input

~~~python
from colebrook_clamond import f_clamond

Re = 7.0e5
relative_roughness = 0.01

f = f_clamond(Re, relative_roughness)

print(f)
~~~

For scalar Reynolds number and roughness inputs, the function returns a Python <code>float</code>.

### Vectorized input

~~~python
import numpy as np
from colebrook_clamond import f_clamond

Re = np.array([3.0e3, 7.0e5, 1.0e7])
K = 0.01

f = f_clamond(Re, K)

print(f)
~~~

NumPy broadcasting allows Reynolds number and relative roughness to be supplied as compatible arrays.

### Iteration control

~~~python
f1 = f_clamond(7.0e5, 0.01, iters=1)
f2 = f_clamond(7.0e5, 0.01, iters=2)
~~~

The default is:

~~~python
iters=2
~~~

This follows the high-accuracy iterative treatment described by Clamond [1].

## District-heating example

The included <code>examplescript.py</code> evaluates representative district-heating pipe scenarios and reports:

- pipe inner diameter;
- absolute roughness;
- relative roughness;
- fluid velocity;
- water density;
- dynamic viscosity;
- Reynolds number;
- Darcy-Weisbach friction factor;
- pressure gradient in Pa/m.

The examples compare:

- service, feeder, and main pipes;
- different pipe roughness values;
- water-property assumptions at 20 °C, 60 °C, and 80 °C;
- different Clamond iteration counts.

Run:

~~~bash
python examplescript.py
~~~

The example water properties are approximate engineering values intended to demonstrate sensitivity. For project calculations, use thermophysical properties consistent with the actual fluid composition, pressure, and temperature range.

## API reference

### <code>f_clamond(R, K=0.0, iters=2)</code>

| Parameter | Meaning | Type |
|---|---|---|
| <code>R</code> | Reynolds number | float or NumPy array |
| <code>K</code> | Relative roughness ε/D | float or NumPy array |
| <code>iters</code> | Number of Clamond refinement iterations | integer |

### Return value

The function returns the **Darcy-Weisbach friction factor** with the broadcasted shape of <code>R</code> and <code>K</code>.

A Python <code>float</code> is returned when both inputs are scalar.

### Input validation

The implementation:

- requires R > 0;
- requires K ≥ 0;
- requires <code>iters ≥ 0</code>;
- warns when R < 2300;
- checks the logarithm-domain condition during iteration.

## Verification

A small regression test suite is included under <code>tests/</code>.

Run:

~~~bash
python -m unittest discover -v
~~~

The tests check:

- scalar return type;
- vectorized output shape;
- positive friction-factor values;
- consistency of the returned friction factor with the Colebrook residual for representative turbulent-flow conditions.

These numerical checks verify the implementation behaviour. They do not replace the primary method publication [1].

## Applications

The solver can be used as a numerical component in:

- district heating and cooling hydraulic models;
- pipe pressure-loss calculations;
- district-heating pipe dimensioning;
- hydronic heating and cooling systems;
- water-distribution modelling;
- pumping-system analysis;
- process piping;
- fluid-mechanics teaching;
- engineering optimization;
- network simulation;
- scientific benchmarking of friction-factor methods.

The function returns only the friction factor. Fluid properties, Reynolds-number calculation, pipe geometry, local losses, pump models, and full network hydraulics remain the responsibility of the calling model.

## Scope and limitations

This repository is deliberately focused.

It does **not** provide:

- a complete pipe-network hydraulic solver;
- automatic pipe dimensioning;
- pump-curve calculations;
- local fitting losses;
- temperature-dependent fluid-property calculations;
- non-Newtonian-fluid models;
- transient hydraulics;
- laminar-flow friction-factor substitution;
- transition-region correlations.

For laminar flow, use the appropriate relation such as **f = 64/Re** for fully developed circular-pipe flow rather than the Colebrook formulation.

## Repository structure

~~~text
.
├── colebrook_clamond.py   # Vectorized Python implementation of Clamond's algorithm
├── examplescript.py       # Engineering and district-heating examples
├── tests/
│   └── test_clamond.py    # Numerical regression tests
├── CITATION.cff           # Citation metadata and attribution
├── requirements.txt       # Python dependency
├── LICENSE                # MIT License for this repository's implementation
└── README.md
~~~

## Attribution and citation

### Original numerical algorithm

The Clamond algorithm must be attributed to **Didier Clamond**:

**[1] Clamond, D. (2009).** Efficient Resolution of the Colebrook Equation. *Industrial & Engineering Chemistry Research, 48*(7), 3665–3671.  
DOI: https://doi.org/10.1021/ie801626g

Preprint:

Clamond, D. (2008). *Efficient resolution of the Colebrook equation.* arXiv:0810.5564.

### Colebrook equation

**[2] Colebrook, C. F. (1939).** Turbulent Flow in Pipes, with Particular Reference to the Transition Region Between the Smooth and Rough Pipe Laws. *Journal of the Institution of Civil Engineers, 11*(4), 133–156.  
DOI: https://doi.org/10.1680/ijoti.1939.13150

### This Python implementation

If you use the source code from this repository, please also identify the implementation as:

**Tol, H. I.** *Colebrook Equation Solver in Python using Didier Clamond's Algorithm.* GitHub repository: <code>DrTol/colebrook-clamond-solver</code>.

The preferred citation metadata is also provided in <code>CITATION.cff</code>.

## Authorship statement

To avoid ambiguity:

> **Didier Clamond is the author of the numerical Colebrook solution algorithm implemented here. Hakan İbrahim Tol is responsible for this repository's Python/NumPy implementation, vectorization, validation logic, engineering examples, tests, and documentation.**

This repository is intended to make Clamond's method accessible within transparent Python-based engineering workflows while preserving clear attribution to the original scientific contribution.

## License

The Python implementation and repository-specific materials are distributed under the **MIT License**.

The license does not alter the scientific attribution of Clamond's original algorithm or the requirement to cite the relevant primary literature in scientific use.

## Acknowledgements

Above all, I give thanks to **Allah, The Creator (C.C.)**, and honor His name **Al-‘Alīm (The All-Knowing)**.

This repository is lovingly dedicated to my parents who have passed away, in remembrance of their guidance and support.

I also thank **ChatGPT by OpenAI** for support in reviewing and improving the Python implementation, tests, and technical documentation.

---

**Keywords:** Colebrook equation Python, Clamond algorithm Python, Darcy friction factor, Darcy-Weisbach friction factor, pipe friction factor, Colebrook solver, hydraulic engineering Python, turbulent pipe flow, relative roughness, Reynolds number, pressure loss Python, pipe pressure drop, district heating hydraulics, district heating Python, water distribution hydraulics, hydronic network modelling, friction factor calculator, Clamond Colebrook solver.
