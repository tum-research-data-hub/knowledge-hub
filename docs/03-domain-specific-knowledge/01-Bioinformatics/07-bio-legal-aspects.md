---
title: Legal Aspects in Bioinformatics
slug: /domain-knowledge/bioinformatics/legal-aspects
---

:::caution Draft, not legal advice
This page is a first draft and has not yet been reviewed by the TUM Legal Office or the TUM Data Protection Officer. It gives orientation only and does not replace legal advice. If you notice errors, please [contact us](mailto:rdhub@mdsi.tum.de).
:::

# **Legal Aspects in Bioinformatics**

This page adds the points that are specific to biological data to the general [Legal Aspects](/general-knowledge/legal-aspects) page. Read that page first for data protection, copyright, licences and contracts. For the ethical side, see [Data & Research Ethics](/general-knowledge/ethics).

## **Quick Check**

| If you work with ... | ... then look at |
|---|---|
| Sequence or omics data from humans | [Human genetic data](#1-human-genetic-and-omics-data) |
| Organisms or samples collected outside Germany, incl. strains from culture collections | [Nagoya Protocol](#2-genetic-resources-nagoya-protocol-and-abs) |
| Sequences downloaded from public databases | [Digital sequence information](#3-digital-sequence-information-dsi) and [database licences](#6-licences-of-databases-and-tools) |
| Genetically modified organisms | [Genetic engineering law](#4-genetic-engineering-and-biosafety) |
| Pathogens or toxins | [Biosecurity and dual use](#5-biosecurity-and-dual-use) |
| Crop varieties and breeding lines | [Plant material](#7-plant-varieties-and-breeding-material) |

## **1\. Human Genetic and Omics Data**

* **Genetic data is a special category of personal data** under the GDPR (Art. 9). This applies to whole genomes and exomes, and usually also to transcriptome, methylation and single-cell data from which genotypes can be inferred.
* **Genomic data cannot be reliably anonymised.** A genome identifies its donor and reveals information about relatives. Removing names is pseudonymisation at best. Treat individual-level human sequence data as personal data throughout its life cycle.
* **Consent must cover what you plan to do**, including archiving and sharing through controlled-access archives. Projects in German university medicine commonly use the broad consent template of the Medical Informatics Initiative.
* **Share through controlled access.** Deposit individual-level human data in the [European Genome-phenome Archive (EGA)](https://ega-archive.org/) or its German node, the [German Human Genome-Phenome Archive (GHGA)](https://www.ghga.de/), where a Data Access Committee decides on requests. Encode the permitted uses with the [GA4GH Data Use Ontology (DUO)](https://github.com/EBISPOT/DUO). Open archives such as ENA, SRA or GEO are not suitable.
* **Human reads hide in non-human data.** Microbiome, metagenome and pathogen samples taken from people contain human reads. Remove them before submitting to open archives.
* **Processing environment.** Analyse such data only on infrastructure approved for it; standard HPC accounts and commercial cloud services are usually not. Ask before uploading.
* The German **Genetic Diagnostics Act (GenDG)** regulates genetic testing for medical purposes and does not apply to research. It becomes relevant when research results are reported back to participants (incidental findings).

See also the RDMkit page on [Human data](https://rdmkit.elixir-europe.org/human_data).

## **2\. Genetic Resources: Nagoya Protocol and ABS**

The **Nagoya Protocol** on Access and Benefit-Sharing (ABS) implements the principle that countries hold sovereign rights over their genetic resources. In the EU it is enforced through **Regulation (EU) No 511/2014**.

* **What is covered:** plants, animals, microorganisms and other biological material containing functional units of heredity, obtained from a country that is party to the Protocol and has access legislation, and used for research on its genetic or biochemical composition. Human genetic resources are not covered.
* **What you must do (due diligence):** before sampling or ordering material, find out whether the provider country requires **prior informed consent (PIC)** and **mutually agreed terms (MAT)**. Keep these documents and pass them on with the material. Recipients of external research funding must file a due diligence declaration.
* **Material from collections is not automatically cleared.** Strains from culture collections, seeds from genebanks and samples from collaborators carry their original conditions with them. Check the accompanying MTA.
* **Where to look:** the [ABS Clearing-House](https://absch.cbd.int/) lists national rules and contact points. In Germany the competent authority is the Federal Agency for Nature Conservation (BfN).
* **Record it as metadata.** Country of origin, collection date, collector, and permit identifiers belong in your sample metadata; sequence archives require the country and collection date for new submissions.

## **3\. Digital Sequence Information (DSI)**

Whether sequence data itself falls under benefit-sharing was disputed for years. The parties to the Convention on Biological Diversity have decided on a multilateral mechanism for sharing benefits from the use of DSI, including a global fund. Open access to public sequence databases remains possible, but the rules are still being implemented, and some countries have national legislation that already covers sequence data. Practical consequences:

* always record and submit the country of origin of sequenced material
* check the conditions of the provider country before publishing sequences of non-European material
* follow the guidance of the sequence archives and of the German Nagoya contact points as the mechanism develops

## **4\. Genetic Engineering and Biosafety**

Work with genetically modified organisms is regulated by the German **Genetic Engineering Act (GenTG)**. It takes place in registered facilities of safety levels S1 to S4 under a project leader and a biosafety officer, and it is subject to record-keeping obligations. For data management this means: construct maps, sequences of modified strains, and risk assessments are part of the legally required records and must be retained, typically longer than the usual ten years for research data. Your institute's biosafety officer is the contact.
At the TUM, information and guidance on Genetic Engineering is available by the Hochschulreferat 6 on their website on [Genetic Engineering at the TUM](https://www.hr6.tum.de/en/hr6/genetic-engineering/).

## **5\. Biosecurity and Dual Use**

Sequences, protocols and models relating to dangerous pathogens and toxins can be dual-use relevant (*dual-use research of concern*). Export control law can apply to the transfer of listed pathogens, their genetic elements and related technology, including data transfers abroad. Consider before publication whether methods or data need restrictions, and involve the TUM ethics and export control contacts in doubtful cases.

## **6\. Licences of Databases and Tools**

Not everything that is freely downloadable is free to use or redistribute.

* **Databases.** Most core resources (INSDC archives, UniProt, Ensembl, PDB) are open, mostly under CC0 or CC BY 4.0. Others are not: KEGG requires a paid licence for bulk download, and several curated resources restrict commercial use or redistribution. A derived dataset can inherit these restrictions.
* **Tools.** Widely used programs such as GeneMark, SignalP or DeepTMHMM are free for academic use only and may not be redistributed, for example inside a public container image. This matters when you publish a workflow.
* **Record versions and licences** of every database and tool you use, both for reproducibility and to know what you may share. See [Gene & Genome Annotation](/domain-knowledge/bioinformatics/gene-annotation#4-databases-and-version-pinning).

## **7\. Plant Varieties and Breeding Material**

* Registered varieties are protected by **plant variety rights** (in Germany the Sortenschutzgesetz; in the EU the Community Plant Variety Office). Use for research and for breeding new varieties is permitted (breeder's exemption), but commercial propagation is not.
* Material from genebanks is usually supplied under the **Standard Material Transfer Agreement (SMTA)** of the International Treaty on Plant Genetic Resources for Food and Agriculture, which sets conditions for use and benefit-sharing.
* Lines received from breeding companies come with individual MTAs that often restrict publication of genotype data. Clarify this before sequencing.

## **8\. Animal Research**

Animal experiments require approval under the German Animal Welfare Act (TierSchG), which implements EU Directive 2010/63/EU. Approval numbers and the ARRIVE reporting items belong in the study metadata. Reusing existing data is an explicit way of applying the 3R principle; see [Reuse First](/general-knowledge/reuse-first).

## **Further Information**

* General [Legal Aspects](/general-knowledge/legal-aspects) and the TUM handout [Legal Aspects of Research Data Management (PDF)](https://mediatum.ub.tum.de/doc/1711145/1711145.pdf)
* RDMkit: [Human data](https://rdmkit.elixir-europe.org/human_data), [Ethical aspects](https://rdmkit.elixir-europe.org/ethics), [GDPR compliance](https://rdmkit.elixir-europe.org/gdpr_compliance)
* [GA4GH Regulatory & Ethics Toolkit](https://www.ga4gh.org/genomic-data-toolkit/regulatory-ethics-toolkit/)
