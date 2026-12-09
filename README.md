# Discrete Models for Borrowing Information in Diagnostic Accuracy Studies

This is a Shiny app which estimates the sensitivity or specificity in a diagnostic accuracy study, borrowing information from historic data. It offers three **discrete mixture priors**, each with identifiable, interpretable borrowing parameters:

- **DPP**: discrete power prior
- **DCP**: discrete commensurate prior
- **DHM**: discrete hierarchical model

*The methods used in this app are... include reference to Jordan's paper here.*

## Quick start

1. **Choose the accuracy measure**: sensitivity or specificity. 
2. **Enter the count data** for both the Historic Data and the Current Data.
3. **Choose a method** and enter its borrowing components (see *Choosing a method* below).
4. **Set the priors and other settings:**
    - **Initial prior:** the Beta hyperparameters $a$ and $b$ for the accuracy measure. DHM also has a prior on $\mu$.
    - **Sample size:** the number of posterior samples drawn.
    - **Grid size:** the number of grid points used by DCP and DHM.
    - **Random seed:** optional. Set it to reproduce results exactly.
5. **Click Estimate Model.**

## Results

The Results card shows the posterior mean, median and standard deviation, the credible interval, and the posterior probability of each borrowing component.

The first estimate uses a 95% HPD interval. To change it, set **CI Level** and **CI Type** (HPD or central) in the Results card and click **Update interval**. The interval is recalculated from the same posterior samples, so the model is not re-estimated.

## Comparing models

**Save model** adds the displayed result to the **Compare Models** card. You can save several intervals for the same model or use different setting/parameters/model type and save a new model. 

While any model is saved, the accuracy measure and data are locked so that all saved models are comparable. **Reset** clears everything and starts again.
