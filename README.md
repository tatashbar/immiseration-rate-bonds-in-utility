# Immiseration at Rate 1/t in a Bonds-in-Utility Economy

A derivation for the example of Auclert, Cai, Rognlie and Straub

Tohid Atashbar. Version v1.0, 11 December 2026. Not yet peer reviewed.

## What this is

A short note (`paper/immiseration_note.pdf`, with its LaTeX source `paper/immiseration_note.tex`) and one program that illustrates its result, with the saved output.

- `paper/`: the note and its source.
- `code/`: the Python program and `README.md`, which describes it.
- `code/outputs/`: the saved output of the program.

## The question

Auclert, Cai, Rognlie and Straub (2024), "Optimal Long-Run Fiscal Policy with Heterogeneous Agents" (draft of September 2024), give in their Section 8.2 a tractable example of long-run immiseration: a representative household with bonds in the utility function, for which the optimal steady-state labor tax approaches 100 percent as the planner's discount factor delta falls to the household's discount factor beta. The note solves the Ramsey problem of this example at delta = beta and asks at what rate consumption falls.

## What is in the note

Proposition 1, for linear labor disutility (nu = 0), delta = beta, 1 + chi - phi G > 0 and a fixed date-0 return:

1. A competitive equilibrium exists exactly under an explicit condition on initial assets.
2. Under that condition a Ramsey optimum exists.
3. At every optimum, consumption is given by an explicit formula and lies between two multiples of 1/t.
4. At every optimum, t c_t tends to (1 + chi)(chi + beta M)/(phi chi) with M = (1 + chi - phi G)/(1 - beta); the after-tax wage and debt also fall like 1/t; labor tends to G; c_{t+1}/c_t tends to 1; and the interest rate tends to the immiseration interest rate r_im of Auclert, Cai, Rognlie and Straub.

So immiseration in this example is harmonic, not exponential.

## What is known and is used as such

The model, the steady-state optimality condition, the immiseration interest rate and the conclusion that the optimal labor tax approaches 1 as delta falls to beta are from Auclert, Cai, Rognlie and Straub (2024), Section 8.2. The note adds the existence of the optimum at delta = beta, the rate 1/t with its constant, and the derivation. Chien and Wen (2024) show for Aiyagari-type economies that the only possible Ramsey steady state has consumption tending to zero.

## Limits

- One example with a representative household. Nothing is said about the heterogeneous-agent economy of Auclert, Cai, Rognlie and Straub.
- Their Proposition 6 is not contradicted. It is stated for the heterogeneous-agent model and for plans in which the after-tax wage decays exponentially; in the example that property does not hold.
- Only nu = 0, log utility of consumption and of wealth, and delta = beta are treated.
- The date-0 return is fixed. Interest rates above -1 and finite household utility are required.
- Uniqueness of the optimum is not shown.
- The program is an illustration without error bounds.
- The checks share the limits of AI-assisted checking. The results have not yet been peer reviewed.

## How to check

The program needs Python 3 and uses only the standard library. From the folder `code/` run `python3 -I immiseration_check.py` (about one minute). `code/README.md` says what it does and what it does not do. The saved output is in `code/outputs/`.

To build the note, run `pdflatex immiseration_note.tex` three times in `paper/`. The reference list is written out in the source, so no bibliography program is needed.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of AI systems, Claude (Anthropic) and Astra 6.2 (OpenAI), inside his own AI modeling tool, Economic Modeling Studio ("The Studio"), https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance. See the section of that name in the note. The author is responsible for the content and for any errors.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive Board, or IMF management.

## Licence

Note, saved output and text: CC BY 4.0. Program: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *Immiseration at Rate 1/t in a Bonds-in-Utility Economy. A derivation for the example of Auclert, Cai, Rognlie and Straub.* Version 1.0, 11 December 2026. https://github.com/tatashbar/immiseration-rate-bonds-in-utility.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
