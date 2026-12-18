---
title: Introduction to Bioinformatics
slug: /domain-knowledge/bioinformatics/introduction
---

:::tip Quick Start by Role

**PhD students & Postdocs** — Start with [Data Types](/domain-knowledge/bioinformatics/bio-data-types) and [Use Cases](/domain-knowledge/bioinformatics/use-cases/reference-based-analysis). For reproducibility, see [Workflow Managers](/general-knowledge/wms) and [Containers](/general-knowledge/containers). Most bioinformatics tools can be installed through Bioconda; see [Conda environments](/general-knowledge/tools/programming-languages#python).

**PIs & Group Leaders** — Review [Metadata standards](/domain-knowledge/bioinformatics/bio-metadata-ontologies) for FAIR compliance and [Repositories](/domain-knowledge/bioinformatics/bio-repo) for data sharing requirements. See also [Data Management Plans](/general-knowledge/metadata#4-data-management-plans-dmps).

**Data Stewards** — Use the full navigation below. Key cross-references: [File Formats](/general-knowledge/file-formats), [Git](/general-knowledge/git), [Infrastructure](/general-knowledge/infrastructure).

:::

# **What is Bioinformatics?**

Bioinformatics is an interdisciplinary field that combines biology, computer science, mathematics, and statistics to analyze and interpret biological data. At its core, bioinformatics develops methods and software tools to understand complex biological systems, particularly at the molecular level.

## **The Need for Bioinformatics**

Modern biological research generates massive amounts of data. A single DNA sequencing experiment can produce billions of nucleotide sequences, and analyzing protein structures, gene expression patterns, or metabolic pathways requires sophisticated computational approaches. Bioinformatics provides the framework to:

- **Store and organize** large-scale biological datasets
- **Analyze sequences** (DNA, RNA, proteins)
- **Predict biological structures** and functions
- **Model biological systems** and their interactions
- **Integrate multi-omics data** for comprehensive understanding

## **Key Application Areas**

### **Genomics**
The study of complete genomes, including genome sequencing, assembly, annotation, and comparative genomics to understand genetic variation and evolution.

### **Transcriptomics**
Analyzing gene expression patterns through RNA sequencing to understand which genes are active under different conditions.

### **Proteomics**
Studying the complete set of proteins in an organism, including protein structure prediction, post-translational modifications, and protein-protein interactions.

### **Metabolomics**
Characterizing metabolic pathways and small molecule profiles to understand cellular metabolism.

### **Systems Biology**
Integrating multiple types of biological data to model and predict the behavior of complex biological systems.

### **Structural Bioinformatics**
Predicting and analyzing three-dimensional structures of biological macromolecules.

## **Bioinformatics at TUM**

The Technical University of Munich is home to world-leading research groups in bioinformatics and computational biology. Below is an overview of chairs and research groups working in this field:

### **Core Bioinformatics and Computational Biology**

Should you find your bioinformatics group missing from the list, please [contact us](mailto:researchdata@tum.de)!

#### **Computational Molecular Medicine**
- **Professor:** Julien Gagneur
- **Focus:** Statistical genomics, regulatory genomics, RNA biology, precision medicine
- **Website:** [Gagneur Lab](https://www.gagneurlab.in.tum.de/)

#### **Data Science in Systems Biology**
- **Professor:** Markus List
- **Focus:** drug repurposing, network bioinformatics, microbiome research
- **Website:** [DaiSyBio](https://www.mls.ls.tum.de/en/daisybio/home/)

#### **Computational Biology**
- **Professor:** Burkhard Rost
- **Focus:** Protein structure and function prediction, machine learning for biological sequences
- **Website:** [Rostlab](https://rostlab.org/)

#### **Genome-Oriented Bioinformatics**
- **Professor:** Dmitrij Frishman
- **Focus:** Genome annotation, functional genomics, systems biology
- **Website:** [Frishman Group](https://www.mls.ls.tum.de/bioinf/startseite/)

#### **Mathematical Modeling of Biological Systems**
- **Professor:** Fabian Theis
- **Focus:** Single-cell genomics, machine learning, systems medicine
- **Website:** [Professor Website](https://www.professoren.tum.de/en/theis-fabian)

#### **Bioinformatics (Straubing)**
- **Professor:** Dominik Grimm
- **Focus:** machine learning, genotype-phenotype relationships, sustainable agriculture
- **Website:** [GrimmLab](https://bit.cs.tum.de/en/)

### **Proteomics and Structural Biology**

#### **Proteomics and Bioanalytics**
- **Professor:** Bernhard Küster
- **Focus:** Mass spectrometry-based proteomics, cancer research, drug discovery
- **Website:** [Küster Lab](https://www.proteomics.wzw.tum.de/)

#### **Computational Mass Spectrometry**
- **Professor:** Mathias Wilhelm
- **Focus:** Mass spectrometry-based proteomics, drug repurposing
- **Website:** [Computational Mass Spectrometry](https://www.mls.ls.tum.de/en/compms/home/)

#### **Biomolecular NMR Spectroscopy**
- **Professor:** Michael Sattler
- **Focus:** Protein structure determination, RNA-protein interactions
- **Website:** [Sattler Lab](https://www.sattlerlab.de/)

#### **Translational Microbiome Data Integration**
- **Professor:** Melanie Schirmer
- **Focus:** human microbiome, host-microbial interactions in diseases
- **Website:** [Translational Microbiome Data Integration](https://www.mls.ls.tum.de/en/mdi/home/)

### **Microbiology and Metagenomics**

#### **Environmental Microbiology**
- **Professor:** Michael Schloter
- **Focus:** Environmental metagenomics, soil microbiology, microbiome research
- **Website:** [Helmholtz Munich - Microbial Ecology](https://www.helmholtz-munich.de/comi)

### **Biophysics and Quantitative Biology**

#### **Cellular Biophysics**
- **Professor:** Andreas Bausch
- **Focus:** Single-molecule biophysics, cell-cell-interactions, organoids
- **Website:** [Bausch Lab](https://www.bauschlab.org)

#### **Neurobiological Engineering**
- **Professor:** Gil Westmeyer
- **Focus:** Molecular imaging, biosensors, cellular dynamics
- **Website:** [Westmeyer Lab](https://www.westmeyerlab.org/)

### **Plant Sciences and Agricultural Genomics**

#### **Plant Breeding**
- **Professor:** Chris-Carolin Schön
- **Focus:** Genomic selection, quantitative genetics, crop improvement
- **Website:** [TUM Plant Breeding](https://www.pflanzenzuechtung.wzw.tum.de/)

#### **Plant Systems Biology**
- **Professor:** Claus Schwechheimer
- **Focus:** Plant hormone signaling, systems approaches in plant biology
- **Website:** [Plant Systems Biology](https://www.mls.ls.tum.de/en/plasysbio/home/)

#### **Computational Plant Biology**
- **Professor:** Nadia Kamal
- **Focus:** Computational genomics, plant evolution, bioinformatics methods development
- **Website:** [Computational Plant Biology](https://www.mls.ls.tum.de/cpb/startseite/)

### **Medical and Clinical Bioinformatics**

#### **AI and Informatics in Medicine**
- **Professor:** Daniel Rückert
- **Focus:** Clinical data analysis, medical Informatics, biostatistics
- **Website:** [AI and Informatics in Medicine](https://kiinformatik.mri.tum.de/en)

#### **Molecular Oncology and Functional Genomics**
- **Professor:** Roland Rad
- **Focus:** Clinical data analysis, cancer research, gene discovery
- **Website:** [Institute of Molecular Oncology and Functional Genomics](https://imo.med.tum.de/en)

## **Infrastructure and Support**

TUM researchers have access to:

- **Leibniz Supercomputing Centre (LRZ)** - High-performance computing and specialized bioinformatics resources
- **Core Facilities** - State-of-the-art equipment for genomics, proteomics, and imaging
- **Munich Data Science Institute (MDSI)** - Training, workshops, and collaboration opportunities
- **TUM ForTe** - Support for ensuring funding, training and education programs
- **TUM Institute of Life Long Learning** - Support for learning skills and for professional development

## **Training and Education**

TUM offers comprehensive bioinformatics education:

- **BSc & MSc Bioinformatics** - Joint program between TUM and LMU Munich
- **Integrated courses** - Available through various life science programs
- **Workshops and seminars** - Hosted by MDSI and individual chairs

## **Getting Started**

If you're new to bioinformatics at TUM:

1. **Explore our resources** - Check out the [Data Types](/domain-knowledge/bioinformatics/bio-data-types) and [Use Cases](/domain-knowledge/bioinformatics/use-cases/reference-based-analysis)
2. **Reuse first** - Before sequencing or scripting, look for existing data in the public [Repositories](/domain-knowledge/bioinformatics/bio-repo) and for community workflows such as nf-core; see [Reuse First](/general-knowledge/reuse-first)
3. **Check the rules** - Human data, material from abroad and GMOs come with obligations; see [Legal Aspects in Bioinformatics](/domain-knowledge/bioinformatics/legal-aspects) and [Data & Research Ethics](/general-knowledge/ethics)
4. **Access infrastructure** - Apply for computing resources at [LRZ](https://www.lrz.de/)
5. **Get support** - Contact [researchdata@tum.de](mailto:researchdata@tum.de) for data management guidance

## **Collaboration Opportunities**

Many TUM bioinformatics groups welcome collaborations. If you have biological data requiring computational analysis or are developing new methods, reach out to any relevant research groups.

---

**This list is continually updated.** If you know of additional bioinformatics or computational biology groups at TUM that should be included, please contact [rdhub@mdsi.tum.de](mailto:rdhub@mdsi.tum.de).
