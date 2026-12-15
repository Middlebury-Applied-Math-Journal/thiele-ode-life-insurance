# Evaluating Numerical Methods for Estimating Reserves using Thiele’s Differential Equation

Life insurance companies must set aside funds, known as reserves, to pay future claim obligations and remain profitable. Thiele's differential equation is a first-order linear ordinary differential equation that models how reserves change over time. This equation can be used by actuaries to determine reserve values at various points in a policy term. The equation becomes complex under time-dependent mortality assumptions, so numerical methods provide a practical approach for solving. This project investigates the accuracy, computational efficiency, convergence, and stability of three numerical methods for estimating reserve values. The performance of the Explicit Euler's method, the Fourth-order Runge-Kutta method, and the implicit trapezoidal method is evaluated under varying mortality assumptions. This project explores when each numerical method is most suitable for estimating life insurance reserves, models the trade-offs, and recommends their best uses.

## File Structure

- `README.md` — this file
- `pdf/` — location of the final PDF paper
- `bio/` — location of bio information and image
- `MATLAB/` — folder holding MATLAB files
    - `experiments/` — location of code recreating all results in paper
    - `results/` — location of exported figures
    - `src/` — location of function files
    - `validation/` — location of code validating core algorithm

## MATLAB Software Instructions
 

## Attribution and AI Disclosure statement
# AI tool usage

Code: Used ChatGPT to decode by asking questions about errors.
Figures: Used ChatGPT to give suggestions on color and aesthetics.
Article: Used Grammarly extension to aid in grammatical issues within prose. Used ChatGPT to give additional feedback on prose structuring issues. 

# Existing Repositories and Code Resources
All code was written from scratch using textbook examples. Additional coding aid from MathWorks. 
