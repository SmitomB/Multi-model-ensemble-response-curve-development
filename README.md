<h1 align="center">A Multi-Model Ensemble to Characterize Nutrient Load-Response Relationships in Lakes</h1>

<p align="center">
  <strong>Smitom S. Borah<sup>1</sup>, Yu-Chen Wang<sup>2</sup>, Alexandria G. Hounshell<sup>3</sup></strong>, Derek Schlea<sup>4</sup></strong>, Serghei A. Bocaniov<sup>5</sup></strong>, Donald Scavia<sup>6</sup></strong>, Daniel R. Obenour<sup>1</sup></strong>
</p>

<p align="center">
  <sup>1</sup>Department of Civil, Construction, and Environmental Engineering, North Carolina State University, Raleigh, NC, 27606, USA<br>
  <sup>2</sup>No. 18, Ln. 8, Minxiang First Street, East Dist., Hsinchu City 300, Taiwan<br>
  <sup>3</sup>National Centers for Coastal Ocean Science, National Oceanic and Atmospheric Administration, Seattle, WA 98115, USA<br>
  <sup>4</sup>LimnoTech, 501 Avis Drive, Ann Arbor, MI 48108, USA<br>
  <sup>5</sup>Ecohydrology Research Group, Department of Earth and Environmental Sciences, University of Waterloo, Waterloo, ON N2L 3G1, Canada<br>
  <sup>6</sup>School for Environment and Sustainability, University of Michigan, Ann Arbor, MI 48103, USA
</p>


## Table of Contents

- [About the Project](#about-the-project)
- [Getting Started](#getting-started)
- [Running Codes](#Running-Codes)

## About The Project

**Abstract**

Characterizing how aquatic ecosystems respond to nutrient load reductions is critical for developing effective eutrophication mitigation strategies. Such load-response relationships, often represented as response curves (RCs), are typically developed from individual water quality models. However, there is growing interest in multi-model approaches to better capture ecosystem behavior and uncertainty. Here, we present a framework for ensemble RC development that integrates multiple models using a weighted, probabilistic approach, characterizing predictive-error and hydro-meteorological uncertainties. We apply this framework to harmful algal blooms (HABs) in the western basin of Lake Erie, U.S., using previously published three statistical and two mechanistic models. The resulting ensemble RC reflects realistic system-scale HAB load-response behavior, broadly reproducing observed bloom dynamics and remaining robust across alternative combinations of contributing models. Our findings indicate a spring (March-July) bioavailable phosphorus load of 45 metric tons per month will result in a mild median HAB size. More broadly, we assess the probability of achieving mild HAB conditions across a range of nutrient loading rates. Overall, this work presents an integrative assessment of nutrient-management targets and associated uncertainties in Lake Erie, while also offering a transferable multi-model ensemble framework for other aquatic systems.

### Data and Resources

All input data and the pre-fit Stan model live in the `Data/` folder:

- `AllModel_HABPredictions.xlsx` — observed and predicted CyI values across models
- `HydrologicUncertainty.xlsx` — hydrologic uncertainty estimates
- `UM_NCSU_RC.xlsx`, `Stanford_RC.xlsx`, `NOAA_RC.xlsx`, `LimnoTech_RC.xlsx`,
  `Waterloo_RC.xlsx` — individual model response curves
- `model_fit_HBM0402_STAN.rds` — saved fitted Stan model, for reproducibility
  without re-running the (slow) Bayesian fit

The full analysis code is in `Codes/ResponseCurveDevelopment.R`.

## Getting Started

The codes in this project are developed in R environment. To install and run R and RStudio on your computer, follow these steps:

### Installing R

1. **Download R:**
   - Visit the [CRAN website](https://cran.r-project.org/).
   - Select your operating system: Windows, macOS, or Linux.
   - Click on the appropriate link to download the R installer.

2. **Install R on Windows:**
   - Click on "Download R for Windows" and then on "base."
   - Download the latest version of R by clicking the link at the top of the new page.
   - Run the downloaded `.exe` file and follow the installation wizard steps.

3. **Install R on macOS:**
   - Click on "Download R for macOS."
   - Download the `.pkg` file for the latest version of R.
   - Run the `.pkg` file and follow the installation instructions.

### Installing RStudio

1. **Download RStudio:**
   - Go to the [RStudio website](https://www.rstudio.com/products/rstudio/download/).
   - Click on "DOWNLOAD" under the RStudio Desktop section.

2. **Install RStudio:**
   - Download the installer for your operating system (Windows `.exe` or macOS `.dmg`).
   - Run the installer and follow the installation prompts.

### Running R and RStudio

1. **Open RStudio:**
   - After installation, open RStudio from your Start menu (Windows) or Applications folder (macOS).

2. **Set Up RStudio:**
   - The RStudio interface consists of multiple panes: Source, Console, Environment, and Files/Plots/Packages/Help.
   - You can write R scripts in the Source pane and execute them in the Console.

The script automatically installs any required packages that are missing
(`tidyverse`, `zoo`, `psych`, `readxl`, `loo`, `reshape2`, `gridExtra`, `truncnorm`,
`rstan`, `matrixStats`, `bayesplot`, `knitr`, `kableExtra`) on first run. By default it loads the
pre-fit Bayesian model saved in `Data/model_fit_HBM0402_STAN.rds` rather than
re-fitting the Stan model, which is slow; the code to re-fit is present but
commented out.

### Additional Resources

For detailed guides and additional resources on installing and using R and RStudio, you can refer to these tutorials:

- [Dataquest: Downloading and Installing R](https://www.dataquest.io/blog/installing-r-on-your-computer/)
- [Stats and R: How to install R and RStudio](https://statsandr.com/blog/how-to-install-r-and-rstudio/)
- [Hands-On Programming with R: Installing R and RStudio](https://rstudio-education.github.io/hopr/a-intro.html)

These guides provide comprehensive instructions and helpful visuals to ensure a smooth installation process.

## Running Codes
Here's a step-by-step guide to how to the codes given here in RStudio:

### Forking a GitHub Repository

1. **Log in to GitHub:**
   - Go to [GitHub](https://github.com) and log in to your account.

2. **Find the Repository:**
   - Navigate to the repository you want to fork. You can use the search bar at the top of the GitHub page.

3. **Fork the Repository:**
   - In the upper right-hand corner of the repository page, click the `Fork` button. This will create a copy of the repository under your GitHub account.

4. **Clone the Forked Repository:**
   - Go to your GitHub profile and find the forked repository.
   - Click on the `Code` button and copy the URL (HTTPS, SSH, or GitHub CLI) of the repository.

### Cloning the Repository in RStudio

1. **Open RStudio:**
   - Launch RStudio on your computer.

2. **Create a New Project:**
   - Go to the `File` menu, select `New Project`, then choose `Version Control`, and then `Git`.

3. **Clone the Repository:**
   - In the `Repository URL` field, paste the URL you copied from GitHub.
   - Choose a directory where you want to store the project locally.
   - Click `Create Project`. RStudio will clone the repository and open it as a new project.

### Running the Code in RStudio

1. **Explore the Project:**
   - In the `Files` pane of RStudio, you can see all the files in the cloned repository.

2. **Open Scripts:**
   - Double-click on the R script (`.R` file) to open it in the `Source` pane.

3. **Run the Code:**
   - You can run the entire script by clicking the `Source` button or by selecting `Code` > `Run Region` > `Run All`.
   - Alternatively, you can run line by line by selecting the line and pressing `Ctrl+Enter` (Windows/Linux) or `Cmd+Enter` (Mac).

### Additional Resources
For further details, refer to these resources:
- [GitHub Docs: Fork a repo](https://docs.github.com/en/get-started/quickstart/fork-a-repo)
- [RStudio Support: Version Control with Git and SVN](https://support.rstudio.com/hc/en-us/articles/200532077-Version-Control-with-Git-and-SVN)
- [Happy Git and GitHub for the useR](https://happygitwithr.com/) - A comprehensive guide on using Git with R.
