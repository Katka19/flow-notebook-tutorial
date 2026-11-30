# Anisotropic flow – hands-on exercise

This is a hands-on exercise for the lecture **FUJS – Physics of ultrarelativistic heavy-ion collisions**
(Lecture 9: Collective flow). You will work with Jupyter notebooks that run directly in your web browser
in **GitHub Codespaces** – you do not need to install anything on your computer.

**Your answers are not written in the notebooks.** Write them in the answer sheet in **Teams**
(in the team of this lecture course). The questions in the notebooks and in the sheet have the same numbers
(Q0.1, Q0.2, …).

## What is this exercise about?

In a heavy-ion collision thousands of particles are produced. In this exercise you will learn how to see
anisotropic flow in their azimuthal angles φ, how to measure it with two-particle correlations,
what can fake it (non-flow), how it depends on the collision centrality, and how radial flow leads to the
mass ordering of v₂.

All data in this exercise come from a **toy Monte Carlo** – a simple simulation written for this exercise,
not real measurements and not a full physics model. Each "event" is just a list of particle angles φ,
generated with a chosen amount of flow (and, in some parts, with jets). The numbers are chosen to be similar
to Pb–Pb collisions at the LHC, but the model is simplified on purpose so that each effect can be seen clearly.
Some details are therefore exaggerated or left out; when this matters, the notebook says so.

## How to start

> **Browser:** Codespaces may not work well in **Safari**. Please use Chrome, Firefox or Edge.

1. On the GitHub page of this repository, click the green **Code** button → **Codespaces** →
   **Create codespace on main**.
2. Wait until the codespace is ready. The first start takes a few minutes, because the needed Python
   packages are installed automatically.
3. In the file list on the left, open the first notebook, `00_distributions.ipynb`.
4. Run the cells from top to bottom: click the **▶ (play) button** to the left of a cell to run it
   (or press **Shift + Enter** inside the cell). You can also use **Run All** at the top of the notebook. The first time you run a cell, you have to choose a kernel – the notebook explains how.

Every cell runs in a few seconds. If something looks wrong, run the notebook again from the top.

## How to work through the exercise

Go through the notebooks **one by one, in this order**. Each notebook builds on the previous one.
Read the text, run the cells, look at the plots, and answer the questions in the answer sheet in Teams.
Some questions are multiple choice; for the others a short answer of one or two sentences is enough.

| Notebook | What you do |
|---|---|
| `00_distributions.ipynb` | **How to read the distributions.** A sample with pure elliptic flow (v₂ = 0.1): you look at the φ distribution of single events, the sum over all events, and the distribution of Δφ between pairs of particles, and you learn what each of them tells you. |
| `01_unknown_samples.ipynb` | **Which sample is which?** Three hidden samples (isotropic, flow, flow + jets). Use what you learned in Exercise 0 to identify them. Only the last question is compulsory, the others guide you to the answer. |
| `02_playground.ipynb` | **Build your own events.** Choose v₂, v₃, v₄, the number of particles and jets yourself, and see how the distributions and the measured v_n{2} change. |
| `03_centrality.ipynb` | **Central or peripheral?** Three hidden samples from different collision centralities. Identify them from v₂{2} and v₃{2}. |
| `04_radial_flow.ipynb` | **Radial flow and mass ordering.** Pions, kaons and protons from an expanding fireball (blast-wave model): how radial flow changes the p_T spectra and v₂(p_T) of particles with different masses. |

## Good to know

- You can change numbers in the notebooks and run cells again as often as you like – you cannot break
  anything. In some notebooks this is the point: they have a **SETTINGS** cell for you to change.
  To start over, close the notebook without saving, or reopen it.
- The file `flowlib.py` contains the code that generates and plots the events. You do not need to read it.
  It also contains the solutions to the hidden samples, so please try the exercises first.
- GitHub gives you a limited number of free Codespaces hours per month. When you are done, stop the codespace:
  **Code** → **Codespaces** → **…** next to your codespace → **Stop codespace**.
