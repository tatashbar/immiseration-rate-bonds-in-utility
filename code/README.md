# Code

One self-contained Python 3 program. It uses only the standard library (`math`, `decimal`). It reads and writes no data files and does not use the network. Its saved output is in `outputs/immiseration_check.txt`.

The statements of the note are established by its proofs. The program is an illustration.

## immiseration_check.py

Command: `python3 -I immiseration_check.py` (about one minute with Python 3.11 on a Windows 11 laptop). Run it from this folder.

What it does, for two parameter sets (A: beta = 0.9, chi = 1, phi = 1, G = 0.5, A_0 = 1; B: beta = 0.96, chi = 0.05, phi = 1, G = 0.2, A_0 = 1):

1. In floating point, for each of 201 values of x_0 it finds by bisection the constant mu for which the path given by formula (1) of the note and the recursion (5) keeps x_t in (chi, x*], and it keeps the x_0 (and the root c_0 of the date-0 equation) with the largest welfare W.
2. At that x_0 it recomputes the path in decimal arithmetic (202 digits for set A, 118 for set B) to date 3000 and prints t c_t, t c_t / L, c_{t+1}/c_t, 1 + r_{t+1} and x_t at six dates, next to the limits L and M/(chi + beta M) of Proposition 1.
3. It prints the largest residuals of the household budget, the Euler equation and the government budget along the path.
4. It checks that 32 exchanges of consumption between two dates, of the kind used in Lemma 4, lower W.

What it does not do: it proves nothing; it has no error bounds; it does not certify that the grid value of x_0 is the global optimum; it covers two parameter sets only.

Last line of output: `DONE`.
