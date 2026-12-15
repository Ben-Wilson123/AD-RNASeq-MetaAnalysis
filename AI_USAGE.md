# AI Usage and Disclosure

## Overview

Artificial intelligence (AI) tools were used throughout the development of this Alzheimer's disease RNA-seq project in scripting, AI-assisted extraction, and study protocol recommendations. All final judgment calls were made by myself. The project combines AI-assisted processes with Python, R, Snakemake, and Jupyter-based analysis. All assistance was done with GPT-5.6 Luna.

## Areas of AI Assistance

### 1. GEO Dataset Discovery and Metadata Extraction

AI-assisted methods supported the initial discovery and organization of potentially relevant GEO datasets. This was two-fold: (1) there were initially archive scripts written for this project, but due to how many single-cell studies were included, the scripting proces was started again, this time in a more efficient route that analyzed directly from gds_results.txt. To make additional considerations, AI-assisted extraction was prompted with, "given the criteria listed below (bulk RNA-seq belonging to humans that included healthy and AD patients, postmortem brain tissue, and ideally participants aged 65+), which studies would be best for analysis?" Final selection was made by myself, not an AI bot.

These criteria included:
- Human postmortem brain tissue.
- Alzheimer's disease versus cognitively healthy controls.
- Bulk RNA sequencing.
- Availability of gene-level count data.
- Sample-level diagnosis and demographic metadata.
- Independent biological donors.

AI-assisted screening helped identify potential data-quality concerns, missing metadata, and methodological inconsistencies.

### 3. Python and R Development

AI tools were used as programming assistants during the development of Python and R scripts. AI-generated code was reviewed, executed, and debugged within the project environment. When scripts crashed or did not run properly, I reviewed the errors as best as I could before prompting to AI to explain the code, possible fixes, and their ramifications.

### 4. Snakemake Workflow Development

AI assistance was used to design and implement the Snakemake workflow. The resulting workflow was tested through Snakemake execution and dry-run validation, which succeeded with no issues. One earlier error is that the original workflow went through the archived metadata scripts, but this was removed from the final version. I was able to tell due to all of the metdata for the 560 studies appearing within the project root.

### 5. ReadMe Formatting

Due to my lack of experience with html and md files in general, I used a general template for this project to include my own thoughts within and develop a comprehensive body of work that looked acceptable. Scripts and study considerations were also inputted from the AI agent, though additional considerations were written by Benjamin Wilson (down to the wire!) and not by an AI agent.

