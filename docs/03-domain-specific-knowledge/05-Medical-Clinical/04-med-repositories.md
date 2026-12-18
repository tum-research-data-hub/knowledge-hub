---
title: Medical & Clinical Repositories
authors: [Frederik Dröst]
slug: /domain-knowledge/medical-clinical/repositories
---

:::caution Work in Progress
This page is currently under development. Content may be incomplete or contain inaccuracies. If you notice any errors or have suggestions, please [contact us](mailto:rdhub@mdsi.tum.de).
:::

# **Medical & Clinical Repositories**

Access to medical and clinical data is often restricted due to privacy regulations. However, several open datasets, controlled-access repositories, and synthetic data sources exist for research purposes.

---

## **Medical Imaging Repositories**

| Repository | Description | Access | Link |
|------------|-------------|--------|------|
| **The Cancer Imaging Archive (TCIA)** | Large archive of medical images for cancer research (CT, MRI, PET) | Open / Controlled | [cancerimagingarchive.net](https://www.cancerimagingarchive.net/) |
| **UK Biobank Imaging** | Brain, cardiac, and body MRI from 100,000+ participants | Controlled | [ukbiobank.ac.uk](https://www.ukbiobank.ac.uk/) |
| **OpenNeuro** | Open platform for sharing neuroimaging data (MRI, EEG, MEG) in BIDS format | Open | [openneuro.org](https://openneuro.org/) |
| **Grand Challenge** | Platform hosting medical imaging challenges with curated datasets | Varies | [grand-challenge.org](https://grand-challenge.org/) |
| **TCGA (The Cancer Genome Atlas)** | Multi-omics cancer data including histopathology images | Controlled | [cancer.gov/tcga](https://www.cancer.gov/ccg/research/genome-sequencing/tcga) |

---

## **Clinical and Health Data**

| Repository | Description | Access | Link |
|------------|-------------|--------|------|
| **MIMIC-IV** | Critical care database with de-identified EHR data from Beth Israel Deaconess Medical Center | Controlled (credentialing) | [physionet.org/content/mimiciv](https://physionet.org/content/mimiciv/) |
| **eICU Collaborative Research Database** | Multi-center ICU dataset with physiological and clinical data | Controlled | [physionet.org/content/eicu-crd](https://physionet.org/content/eicu-crd/) |
| **PhysioNet** | Archive of physiological signals (ECG, EEG, etc.) and clinical data | Open / Controlled | [physionet.org](https://physionet.org/) |
| **ClinicalTrials.gov** | Registry of clinical studies with protocols and summary results | Open | [clinicaltrials.gov](https://clinicaltrials.gov/) |
| **EU Clinical Trials Register** | European register of clinical trials with protocols | Open | [clinicaltrialsregister.eu](https://www.clinicaltrialsregister.eu/) |

---

## **Synthetic and Benchmark Data**

| Resource | Description | Link |
|----------|-------------|------|
| **Synthea** | Open-source synthetic patient generator producing realistic FHIR/C-CDA records | [synthetichealth.github.io/synthea](https://synthetichealth.github.io/synthea/) |
| **Medical Segmentation Decathlon** | 10 curated medical image segmentation tasks for benchmarking | [medicaldecathlon.com](http://medicaldecathlon.com/) |

---

## **Terminology and Knowledge Bases**

| Resource | Description | Link |
|----------|-------------|------|
| **UMLS (Unified Medical Language System)** | NLM's metathesaurus integrating 200+ biomedical vocabularies | [nlm.nih.gov/research/umls](https://www.nlm.nih.gov/research/umls/) |
| **BioPortal** | Repository of biomedical ontologies | [bioportal.bioontology.org](https://bioportal.bioontology.org/) |
| **DrugBank** | Comprehensive drug and drug target database | [drugbank.com](https://go.drugbank.com/) |

---

## **Important Note on Data Access**

Many medical datasets require:
1. **Institutional ethics approval** or IRB review
2. **Data use agreements (DUA)** specifying permitted uses
3. **CITI training** or equivalent research ethics certification
4. **Controlled-access applications** with justification of research need

Always check access requirements before planning analyses with clinical data.
