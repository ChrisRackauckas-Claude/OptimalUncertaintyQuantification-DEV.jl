### A Pluto.jl notebook ###
# v0.20.8

using Markdown
using InteractiveUtils

# ╔═╡ 5d5ebe2d-48f2-40a2-85ec-bf9e4f31d032
begin
    using Pkg
    Pkg.activate(Base.current_project())
end

# ╔═╡ 7bc43dee-d487-4b8d-8414-0b7959ce287c
begin
    using FileIO: load
    using Images: Images
    measure_intuition_path = "measure_intuition.png"
    load(measure_intuition_path)
end

# ╔═╡ b380d343-6206-4eff-9516-9c7303f6aa0b
using Symbolics, SymbolicOUQ

# ╔═╡ c3ea0664-4c54-44c1-8168-a032749da259
md" # Introduction to Optimal Uncertainty Quantification (OUQ)"

# ╔═╡ b4956f6f-4782-46c4-9de1-72a6e2967f36
md"This notebook provides an introductory tutorial on OUQ. It presents both the mathematical formulation and the `SymbolicOUQ.jl` interface within `OptimalUncertaintyQuantification.jl`. It also presents certain useful internal `SymbolicOUQ.jl` functions."

# ╔═╡ 8c697e3b-b504-4360-9803-9764dcb8275e
md" ## Mathematical Preliminaries: 

We follow the presentation and notation of [1] particularly chapters 6-10 which are useful background reading. 

- ###### Probability Space ([1] Definition 7.3.)
A probability space is a measure space $(\mathit{\Omega}, \mathcal{F}, \mathbb{P})$ where:

i. The sample space $\mathit{\Omega}$ is an abstract set of points, called sample points.

ii. The $\sigma$-algebra $\mathcal{F}$ contains some subsets of $\mathit{\Omega}$, called events.

iii. The probability measure $\mathbb{P} : \mathcal{F} \to [0, 1]$ is a finite measure that satisfies $\mathbb{P}(\mathit{\Omega}) = 1$. It assigns a probability to each event.



- ###### Real Random Variable ([1] Definition 8.1.):
A real random variable is a measurable function $h : \mathit{\Omega} \to \mathbb{R}$



- ###### The Law or Distribution of a Real Random Variable ([1] Definition 8.4.):

The random variable $h$ defines a measure $\mu_h: \mathcal{B}(\mathbb{R}) \to [0, 1]$ on subsets of $\mathbb{R}$. $\mu_h$ is also called the law or distribution of $h$. For each (Borel) set $B \in \mathcal{B}(\mathbb{R})$, the law tells us the probability $\mu_h(B)$ that the random variable $h$ takes a value in $B$. 

The intuition depicted in Figure 1 below is that $h$ pushes the distribution $\mathbb{P}$ of probability on the sample space $\mathit{\Omega}$ forward to a distribution $\mu_h$ of probability on the real line $\mathbb{R}$. 


For this tutorial, we are interested in two scalar-valued random variables $h : \mathit{\Omega} \to \mathbb{R}$ and $m: \mathit{\Omega}\to \mathbb{R}$. These two random variables create two new measure spaces $(\mathbb{R}, \mathcal{B}(\mathbb{R}), \mu_h)$ and $(\mathbb{R}, \mathcal{B}(\mathbb{R}), \mu_m)$ respectively. "

# ╔═╡ 3c190b02-03fd-4e40-9d36-8257476d194a
md"
- ###### Expectation of (an observable of) a real random variable $h$ ([1] Proposition 9.4.):
We are interested in (measurable) test functions of the form $\alpha : \mathbb{R} \to \mathbb{R}$. The expectation of (an observable $\alpha$ of) a random variable $h$ is given by the following Lebesgue integral:

$\mathbb{E}[\alpha(h)] = \int_{\mathbb{R}} \alpha(x) \mu_h(dx)$.

Thus, to compute the expectation of a function $\alpha(h)$ of a random variable $h$, we integrate the function $\alpha$ with respect to the law $\mu_h$.  

- ###### Raw moment/ $n$th polynomial moment of a real random variable $h$ ([1] Example 10.5.):
For a natural number $n \in \mathbb{N}$, the $n$th raw/polynomial moment is: 

$\mathbb{E}[h^n] = \int_{\mathbb{R}} x^n \mu_h(dx)$.

"

# ╔═╡ b877ea20-d5ac-4e94-a947-cbaef9314d6b
md"
- ###### Pair of Real Random Variables, Joint Laws ([1] Definition 8.23.)
Commonly random variables are grouped together. First, we consider a pair $(h, m)$ that collects the two random variables together. The extension to larger groups is straightforward.

The joint law of the pair $(h, m)$ denoted $\mu_{hm}: \mathcal{B}(\mathbb{R²}) \to [0, 1]$ i.e., $(h,m)$ pushes the distribution $\mathbb{P}$ of probability on the sample space $\mathit{\Omega}$ forward to a distribution $\mu_{hm}$ of probability on the real plane $\mathbb{R²}$. 


- ###### Product Measures ([1] chapter 6.2.)

Once again consider the two measure spaces associated with $h$ and $m$ $(\mathbb{R}, \mathcal{B}(\mathbb{R}), \mu_h)$ and $(\mathbb{R}, \mathcal{B}(\mathbb{R}), \mu_m)$. We wish to generate a product measure space $(\mathbb{R} \times \mathbb{R}, \mathcal{B}(\mathbb{R} \times \mathbb{R}), \mu_{h} \times \mu_{m})$. Under certain reasonable conditions (see [1] Theorem 6.14), the product measure exists and is unique, and it satisfies: 

$(\mu_{h} \times \mu_{m})(E \times F) = \mu_{h}(E) . \mu_{m}(F) \text{,  for all } E \in \mathcal{B}(\mathbb{R}) \text{ and } F \in \mathcal{B}(\mathbb{R})$ 

- ###### Independence of Real Random Variables ([1] Definition 8.25.)
Consider a pair $(h, m)$. $h$ and $m$ are independent if and only if the joint law is the product measure. Independence allows the determination of the joint law from marginal laws. In general without independence, marginal laws are not sufficient to determine the joint law. 

The figure below from [1] provides the intuition for integration over a product measure space. 

"

# ╔═╡ 25cabb98-e179-4f42-90b1-8a6448c909d2
begin
    product_measure_integration_path = "product_measure_integration.png"
    load(product_measure_integration_path)
end

# ╔═╡ 9b02577a-60ce-41ba-b5e0-7c6d27ec12b1
md"- ###### Example: Composing Real Random Variables

For this example, let us think of the real random variables $h$ and $m$ as representing the height and mass of a human. We assume that these two are independent random variables. Further, we assume we have information on the ranges of heights to be between 1.5 and 1.9 m and masses between 60 and 100 kgs i.e.: $h \in [1.5, 1.9], m \in [60.0,100.0]$. 

We can represent this in `SymbolicOUQ` as follows:
"

# ╔═╡ f073deb6-7f03-4f0d-aa78-5de27b866a6a
rand_vars = @random_variables begin
    Independent(h, bounds = (1.5, 1.9))
    Independent(m, bounds = (60.0, 100.0))
end

# ╔═╡ 7d85acc9-1e1b-4405-be50-1b57a9893dfa
md"Furthermore, assume we have information on the first and second raw (not central!) moments of $h$ and $m$:"

# ╔═╡ 824f048e-5ea9-4215-a5f3-ac0c6d8ddb47
constraints = [
    𝔼(h) ~ 1.8
    𝔼(m) ~ 80.0
    𝔼(h^2) ~ 3.31
    𝔼(m^2) ~ 6080
]

# ╔═╡ 06584e81-586b-4f3b-bb81-67a67818c74d
admissible_set = AdmissibleSet(rand_vars, constraints)

# ╔═╡ 17105e14-63a7-4156-831e-7b0a53e5a425
md"The quantity of interest is the body mass index ($BMI$) calculated as: $BMI = m/(h²)$. $BMI$ is another random variable that is composed of $h$ and $m$. 

In particular, we want to solve two problems: 

- Problem 1) Compute the maximum possible expected $BMI$ i.e., solve: 

$\max_{\mu_{mh} \in \mathcal{A}} \mathbb{E}[BMI]$

- Problem 2) Compute the maximum possible probability that the $BMI$ is greater than or equal to 23.0. 

$\max_{\mu_{mh} \in \mathcal{A}} \mathbb{P}[BMI >= 23.0]$

In both these cases, the computed extremal (joint) measure $\mu_{mh}$ should be consistent with the information we already have on the bounds and raw moments. This is encoded in the admissible set $\mathcal{A}$ which is defined as the set of all consistent measures (see [2] Eq. 6). 
"



# ╔═╡ 6c025385-055e-4d54-9a11-481eb4cd8037
BMI = m/h^2 # Specify the quantity of interest

# ╔═╡ 06864027-ac7f-4e0e-9801-1bbbafda3983
problem_1_objective = 𝔼(BMI)

# ╔═╡ 9ac07742-035c-45aa-abd5-31d1bd8b3345
ouq_sys_problem_1 = OUQSystem(;
    objective = problem_1_objective,
    admissible_set,
    reduction_alg = WinklerExtremalMeasures(),
)

# ╔═╡ 4a6ea727-61ca-4a3d-baa8-a922ada9a862
#ouq_prob_1 = OUQProblem(ouq_sys_problem_1, OptimizationModel(), Oracle())

# ╔═╡ 6472673d-f701-4be2-b84e-5ddb18d5d78d


# ╔═╡ 1cf8cb41-893a-4f9b-8701-2b55b419e983
md"Product measure of pair composed of random variables each with a law that is a discrete/Dirac measure with a known number of support points. [TODO]"

# ╔═╡ eb4ade2e-37ba-46bf-85f1-b997d843bf85
md"- ###### Under The Hood: 

We use Problem 2 as an opportunity to look under the hood of `SymbolicOUQ.jl`
"

# ╔═╡ ee679df8-677c-46b9-b709-e7c2658465b2
begin
    BMI_upper_condition = 23.0
    problem_2_objective = ℙ(BMI ≳ BMI_upper_condition)
    nothing
end

# ╔═╡ 43917ce3-8ca4-4727-bffa-72f5be07f8e5
begin
    ouq_sys_problem_2 = OUQSystem(;
        objective = problem_2_objective,
        admissible_set,
        reduction_alg = WinklerExtremalMeasures(),
    )
    nothing
end

# ╔═╡ 103d999d-bcf0-4584-b97d-c2fd2b7d61a7
md"## References: 
[1] Tropp, Joel A. Probability Theory & Computational Mathematics. (2024). https://tropp.caltech.edu/notes/Tro24-Probability-Theory-LN.pdf

[2] Gerlach, Adam R. Von Moll, Alexander. An Overview of Rigorous Optimal Uncertainty Quantification & Optimization. (2025)."

# ╔═╡ cc6f43e8-3eb8-4b93-9af3-7b15576c6c9d
html"""<style>
main {
    max-width: 96%;
    margin-left: 1%;
    margin-right: 2% !important;
}
"""

# ╔═╡ Cell order:
# ╟─c3ea0664-4c54-44c1-8168-a032749da259
# ╟─b4956f6f-4782-46c4-9de1-72a6e2967f36
# ╟─8c697e3b-b504-4360-9803-9764dcb8275e
# ╟─7bc43dee-d487-4b8d-8414-0b7959ce287c
# ╟─3c190b02-03fd-4e40-9d36-8257476d194a
# ╟─b877ea20-d5ac-4e94-a947-cbaef9314d6b
# ╟─25cabb98-e179-4f42-90b1-8a6448c909d2
# ╟─9b02577a-60ce-41ba-b5e0-7c6d27ec12b1
# ╟─5d5ebe2d-48f2-40a2-85ec-bf9e4f31d032
# ╠═b380d343-6206-4eff-9516-9c7303f6aa0b
# ╠═f073deb6-7f03-4f0d-aa78-5de27b866a6a
# ╟─7d85acc9-1e1b-4405-be50-1b57a9893dfa
# ╠═824f048e-5ea9-4215-a5f3-ac0c6d8ddb47
# ╠═06584e81-586b-4f3b-bb81-67a67818c74d
# ╟─17105e14-63a7-4156-831e-7b0a53e5a425
# ╠═6c025385-055e-4d54-9a11-481eb4cd8037
# ╠═06864027-ac7f-4e0e-9801-1bbbafda3983
# ╠═9ac07742-035c-45aa-abd5-31d1bd8b3345
# ╠═4a6ea727-61ca-4a3d-baa8-a922ada9a862
# ╠═6472673d-f701-4be2-b84e-5ddb18d5d78d
# ╟─1cf8cb41-893a-4f9b-8701-2b55b419e983
# ╠═eb4ade2e-37ba-46bf-85f1-b997d843bf85
# ╠═ee679df8-677c-46b9-b709-e7c2658465b2
# ╠═43917ce3-8ca4-4727-bffa-72f5be07f8e5
# ╟─103d999d-bcf0-4584-b97d-c2fd2b7d61a7
# ╟─cc6f43e8-3eb8-4b93-9af3-7b15576c6c9d
