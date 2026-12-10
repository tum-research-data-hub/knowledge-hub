---
title: Reuse First
slug: /general-knowledge/reuse-first
sidebar_position: 1
---


# **Reuse First: Existing Data and Workflows**

Before you generate new data or write a new pipeline, check what already exists. Somebody may have measured what you need, and somebody has almost certainly already built, tested and documented the analysis you are about to script.

**Why it pays off**

* **Time and cost.** Sequencing runs, field campaigns and simulations are expensive; downloading is not.
* **Statistical power.** Public datasets can serve as controls, replication cohorts or training data.
* **Comparability.** Results produced with a community workflow can be compared directly with other studies.
* **Fewer experiments.** Reuse reduces animal experiments and resource use (see [Data & Research Ethics](/general-knowledge/ethics)).
* **Funders ask for it.** Data management plans are expected to justify why new data must be created.

## **1\. Reusing Data**

### **Finding data**

The TUM Research Data Hub keeps the central list of search services (DataCite Commons, BASE, B2FIND, OpenAIRE Explore, re3data and others) on its [**Reuse Data**](https://web.tum.de/en/researchdata/support-information/reuse-data/) page. Start there. In addition:

* **Follow the literature.** Data availability statements of key papers in your field point to the repositories your community actually uses.
* **Use discipline-specific archives**, which offer far better search by organism, method or variable than general search engines. See the [Repository Collections](/general-knowledge/repo) page and the domain sections below.
* **Ask.** Core facilities, collaborators and your Data Steward often know of unpublished or hard-to-find datasets.

### **Checking whether a dataset is usable**

| Check | Ask yourself |
|---|---|
| **Licence and access** | Is there a licence, and does it permit my use? No licence means no permission. Is access controlled, and do the conditions fit my project? See [Legal Aspects](/general-knowledge/legal-aspects). |
| **Documentation** | Do the metadata describe samples, methods and processing well enough to interpret the values? |
| **Quality** | Was the data curated or peer reviewed (data paper)? Can I run my own quality control on the raw data? |
| **Version** | Which version or release am I using, and is it fixed by a DOI or accession number? |
| **Fit** | Do population, conditions, instruments and resolution match my research question? |

### **Citing data**

Cite datasets like publications: creator, year, title, repository, version, and persistent identifier (DOI or accession number). Cite the dataset itself, not only the paper describing it. See the [TUM Citation Guide (PDF)](https://mediatum.ub.tum.de/doc/1236069/1236069.pdf).

## **2\. Reusing Workflows**

Writing a pipeline from scratch is rarely necessary for standard analyses. Community workflows are tested on many datasets, documented, containerised and citable.

| Registry | What you find |
|---|---|
| [**nf-core**](https://nf-co.re/) | Peer-reviewed Nextflow pipelines, mainly for the life sciences, with containers and test data |
| [**Snakemake Workflow Catalog**](https://snakemake.github.io/snakemake-workflow-catalog/) | Snakemake workflows that follow the standardised structure for deployment |
| [**WorkflowHub**](https://workflowhub.eu/) | Registry for workflows in any language (Nextflow, Snakemake, Galaxy, CWL), with DOIs |
| [**Galaxy**](https://usegalaxy.eu/) and the [Intergalactic Workflow Commission](https://iwc.galaxyproject.org/) | Ready-to-run workflows in a web interface, without command-line work |
| [**Dockstore**](https://dockstore.org/) | Containerised workflows and tools, strong in biomedical research |

Before adopting a workflow, check that it is actively maintained, that it has a licence, that it ships test data, and that it runs on your infrastructure (see [Workflow Management Systems](/general-knowledge/wms) and [Containers](/general-knowledge/containers)). Then pin the workflow version and cite it.

The same applies below the workflow level: prefer maintained packages and existing container images (e.g. [BioContainers](https://biocontainers.pro/)) over your own builds.

## **3\. Common Problems**

| Problem | What helps |
|---|---|
| **No licence or unclear terms** | Contact the authors and ask them to add a licence; keep their written permission. |
| **Thin or inconsistent metadata** | Go back to the publication and its supplement; contact the authors; document the assumptions you make. |
| **Batch effects when combining datasets** | Start from raw data and reprocess everything with the same workflow; include the source as a covariate; check with exploratory plots before modelling. |
| **Different reference versions** (genome builds, annotation releases, coordinate reference systems, unit conventions) | Record the version of every reference; convert all datasets to one reference before combining. |
| **Identifier mapping** (changed or database-specific IDs) | Use official mapping services and keep the mapping table with the date of retrieval. |
| **Data changes or disappears** | Prefer versioned, DOI-registered sources; note the access date; keep a checksum of what you downloaded. |
| **Only processed data is available** | Check whether the processing fits your question; otherwise ask for raw data. |
| **Workflow does not run on your system** | Use the provided containers and configuration profiles; ask in the community channels before rewriting. |
| **Restrictions on personal data** | Read the data use conditions before applying; plan for the time the access request takes. |

## **4\. Domain-Specific Resources**

| Domain | Data | Workflows and tools |
|---|---|---|
| **Bioinformatics** | [Repositories](/domain-knowledge/bioinformatics/bio-repo), [OmicsDI](https://www.omicsdi.org/) (search across omics archives), [Omigator](https://omigator.rickinto.place/) (experimental community project: screens GEO datasets against your criteria with a language model; check every result yourself, and do not describe unpublished project details) | nf-core, Galaxy, [Bioconda](https://bioconda.github.io/), [bio.tools](https://bio.tools/) |
| **Geospatial & Earth Observation** | [Repositories](/domain-knowledge/geospatial/repositories) | See the [use cases](/domain-knowledge/geospatial/use-cases/land-cover-classification) |
| **Chemistry & Materials** | [Repositories](/domain-knowledge/chemistry-materials/repositories) | |
| **Simulation & Modeling** | [Repositories](/domain-knowledge/simulation-modeling/repositories) (benchmark and validation cases) | |
| **Medical & Clinical** | [Repositories](/domain-knowledge/medical-clinical/repositories) | |
| **High Energy Physics** | [Repositories](/domain-knowledge/high-energy-physics/repositories) | |

## **Further Information**

* [TUM Research Data Hub: Reuse Data](https://web.tum.de/en/researchdata/support-information/reuse-data/)
* [RDMkit: Existing data](https://rdmkit.elixir-europe.org/existing_data) (life sciences)
* Gregory K. et al. (2018): [Eleven quick tips for finding research data](https://doi.org/10.1371/journal.pcbi.1006038). *PLoS Computational Biology*.
