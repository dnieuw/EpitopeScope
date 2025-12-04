# EpitopeScope: T-Cell Epitope Prediction & Analysis Dashboard

🧬 **Predict how SARS-CoV-2 mutations impact T-cell epitope recognition**

EpitopeScope is an interactive Shiny dashboard that integrates viral genomics, immunoinformatics, and population-level HLA data to help researchers understand the immunological implications of viral mutations.

## ✨ Features

- **📊 IEDB Assay Data Explorer**: Browse experimentally validated T-cell epitopes from the Immune Epitope Database
- **🧬 Nextclade Mutation Analyzer**: Upload viral sequencing data and analyze amino acid mutations across different variants
- **🎯 MixMHCpred Integration**: Predict how mutations affect HLA-peptide binding affinity using machine learning
- **📈 Binding Perturbation Analysis**: Visualize changes in epitope binding prediction scores with interactive heatmaps
- **🌍 Population HLA Profiling**: Explore HLA-I allele distributions across global populations using UMAP visualization

## 🚀 Quick Start

### Prerequisites

- R (≥ 4.0)
- Rstudio
- Python environment (automatically managed via `reticulate`)
- Required R packages (automatically installed via prompts on first run)

### Installation

```bash
# Clone the repository
git clone https://github.com/dnieuw/EpitopeScope.git
cd EpitopeScope

# Launch the Shiny app
R -e "shiny::runApp('tcell_pred_app')"
```

Or open the `tcell_pred_app.Rproj` file in RStudio and click "Run App".

## 📖 Workflow Guide

### 1. Review Reference Epitopes
Start in the **IEDB Assay Data** tab to explore experimentally validated T-cell epitopes for SARS-CoV-2.

### 2. Upload Viral Sequences
Use the **Nextclade Mutants** tab to upload your NDJSON file from [Nextclade](https://clades.nextstrain.org/). This file should contain amino acid substitution data for your viral sequences.

### 3. Browse Mutations
The **Nextclade Mutants** tab displays all mutations found in your uploaded data, organized by position and variant.

### 4. Analyze Epitope Predictions
The **Peptide Predictions** tab shows:
- **Epitope Coverage Plot**: Identifies which positions are covered by known epitopes
- **Prediction Results Table**: Detailed predictions with binding scores and perturbation metrics
- **Binding Perturbation Heatmap**: Visual comparison of wild-type vs. mutant binding predictions

### 5. Explore HLA Population Data
The **HLA-I Population data** tab visualizes HLA allele frequencies derived from [allelefrequencies.net](https://www.allelefrequencies.net/) across different geographic regions using UMAP-based clustering. Based on the differences in allele frequencies the impact of lost T-cell epitopes due to mutations in the uploaded viral variants can be seen as a scaled score calculated as `HLA-I frequency in the population` * `Number of binding peptides lost`. By selecting multiple populations the impact of mutations on potential T-cell epitope binding can be compared.

## 📁 Data Format

### Required Nextclade NDJSON Format

The Nextclade NDJSON file must contain:
- `aaSubstitutions`: Amino acid substitution data
- `customNodeAttributes`: Variant and lineage information

Generate this format from from [Nextclade](https://clades.nextstrain.org/). Be sure to download the NDJSON, not the regular JSON.

## 🔧 Technical Architecture

- **Frontend**: Shiny Dashboard (R) for interactive UI
- **Backend**: R with data.table for fast data manipulation
- **ML Predictions**: MixMHCpred 3.0 (Python implementation) via reticulate
- **Visualization**: ggplot2, plotly, and UMAP clustering
- **Data**: IEDB T-cell assays, UniProt annotations, Nextclade data, allelefrequency data

## 📚 References

- **IEDB**: [Immune Epitope Database](https://www.iedb.org/)
- **Nextclade**: [SARS-CoV-2 Genomic Clade Assignment](https://clades.nextstrain.org/)
- **MixMHCpred 3.0**: [GitHub Repository](https://github.com/GfellerLab/MixMHCpred)
- **MixMHCpred 3.0 (python implementation)**: [GitHub Repository](https://github.com/dnieuw/MixMHCpred)
- **Allele frequency data**: [Allele Frequency Net Database](allelefrequencies.net)

## 📄 License

This project is licensed under the MIT License.  
However, it uses MixMHCpred as an external dependency.  
MixMHCpred is provided by the Ludwig Institute for Cancer Research under an Academic Non-Commercial License.  
You must comply with MixMHCpred’s license when using this software.  
See the MixMHCpred license here: https://github.com/GfellerLab/MixMHCpred.  

## 👨‍🔬 Authors

**David Nieuwenhuijse**  
Viroscience Department  
Erasmus MC, Rotterdam

## 📧 Contact & Support

For questions, issues, or feedback, please open a GitHub Issue.

---

## 🤖 Disclaimer

Parts of this software, including documentation and configuration, were generated with the assistance of an AI assistant (GitHub Copilot).

---

**Last Updated**: December 2025  
**Version**: 1.0.0

