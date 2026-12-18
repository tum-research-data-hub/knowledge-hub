---
title: Data & Research Ethics
slug: /general-knowledge/ethics
sidebar_position: 2
---

# **Data & Research Ethics**

Ethics in data-focused research asks more than "is this allowed?". Something can be legal and still be unfair, careless, or harmful, and the law often lags behind what is technically possible. Legal requirements are covered separately under [Legal Aspects](/general-knowledge/legal-aspects); this page is about the judgement calls that remain when the legal questions are answered.

Ethical questions do not only arise in medicine. They appear whenever data is about people, comes from people or communities, or is used to make decisions that affect them, and whenever results can be misused or misread.

## **1\. Ethical Questions Along the Data Life Cycle**

The [Ethical Data Initiative](https://ethicaldatainitiative.org/data-ethics/), which TUM co-hosts, describes data ethics not as a fixed code of conduct but as a practice: at every step, ask which choices were made, why, and who benefits or bears the risk. The table applies this to the research data life cycle.

| Phase | Questions to ask |
|---|---|
| **Planning** | Is new data collection necessary, or does suitable data already exist ([Reuse First](/general-knowledge/reuse-first))? Who is affected by the research, and were they involved? Does the project need an ethics vote? |
| **Collecting** | Do participants understand what they consent to, including later reuse and sharing? Is the sample representative, or are groups systematically missing? Were samples and data obtained fairly from their countries and communities of origin? |
| **Processing & analysing** | Are exclusion criteria, outlier removal and parameter choices documented and justified, or tuned towards a desired result? Could the analysis re-identify individuals? Is the computational effort proportionate (energy and resource use)? |
| **Using AI and machine learning** | Is the training data biased, and does the model perform equally well across groups? Can the results be explained and checked? Is the use of generative AI disclosed, and was confidential or personal data entered into external services? |
| **Publishing & sharing** | How open can the data be without harming participants, communities, endangered species or security interests? Are contributors, including data collectors and curators, credited? |
| **Archiving & reuse** | Does a new use still match the purpose the data was given for? Who decides on access in ten years, when the project team has moved on? |

## **2\. Core Principles and Frameworks**

* **Good research practice.** The [DFG Code of Conduct "Guidelines for Safeguarding Good Research Practice"](https://wissenschaftliche-integritaet.de/en/) is binding for all DFG-funded institutions, including TUM. It covers honest documentation, traceability of results, authorship, and access to the underlying research data. The [TUM Guidelines for Handling Research Data](https://web.tum.de/en/researchdata/tum-guidelines/) implement the data-related parts.
* **FAIR and CARE.** The FAIR principles make data technically reusable. The [CARE Principles for Indigenous Data Governance](https://doi.org/10.5334/dsj-2020-043) (Collective benefit, Authority to control, Responsibility, Ethics) add the perspective of the people and communities the data comes from. "As open as possible, as closed as necessary" is the usual way to balance both.
* **Informed consent and respect for persons.** Consent must be voluntary, informed, documented and revocable. Ethically valid consent and a legal basis under data protection law are two separate things; a project with human participants needs both.
* **Fairness and bias.** Data reflects who was measured and how. Unbalanced datasets lead to results and models that work worse for under-represented groups. Report the composition and known limitations of your data.
* **Dual use and security.** Some results, methods or datasets can be misused to cause harm (e.g. pathogen research, surveillance technology, some AI models). Consider this before publication, not after.
* **Animals and the environment.** Research with animals follows the 3R principle (Replace, Reduce, Refine); reusing existing data is one of the most direct ways to reduce animal experiments. Large computations and data storage have an environmental cost that should be proportionate to the expected benefit.
* **Responsible use of generative AI.** The European Commission's [Living Guidelines on the Responsible Use of Generative AI in Research](https://research-and-innovation.ec.europa.eu/document/download/2b6cf7e5-36ac-41cb-aab5-0d32050143dc_en?filename=ec_rtd_ai-guidelines.pdf) ask researchers to remain accountable for AI-assisted output, to disclose substantial AI use, to protect unpublished and personal data, and to verify AI-generated content, including citations.

## **3\. When Do You Need an Ethics Review?**

An ethics vote from an ethics committee is typically required, or expected by funders and journals, for:

* research with human participants, human biological samples or personal data, including surveys, interviews and user studies
* research with data from patients or from social media and other sources where people did not expect to become research subjects
* research involving vulnerable groups
* research with a recognisable risk of misuse (dual use)

Animal experiments are approved through a separate procedure by the competent authority. Apply early: an ethics vote cannot be obtained retrospectively, and many journals refuse manuscripts without one.

## **4\. Domain-Specific Aspects**

Most ethical questions are shared across disciplines, which is why they are collected on this page. Where a discipline has distinct issues, they are described in the respective domain section:

* **Bioinformatics:** human genetic data, benefit-sharing for genetic resources, pathogen research; see [Legal Aspects in Bioinformatics](/domain-knowledge/bioinformatics/legal-aspects)
* **Medical & Clinical:** patient consent, anonymisation, incidental findings; see the [Medical & Clinical introduction](/domain-knowledge/medical-clinical/introduction)
* **Geospatial & Earth Observation:** location privacy, high-resolution imagery of private property, sensitive locations of protected species or sites

## **5\. Contacts and Further Resources**

**At TUM**

* [**Ethical Data Initiative (EDI)**](https://ethicaldatainitiative.org/): consultation, discussion series and training on data ethics, co-hosted at TUM. Its [resource collection](https://ethicaldatainitiative.org/resources/) and [glossary](https://ethicaldatainitiative.org/glossary/) are good entry points.
* [**TUM Research Data Hub**](https://web.tum.de/en/researchdata/support-information/submit-application-planning/): support for the data ethics parts of funding applications and data management plans ([researchdata@tum.de](mailto:researchdata@tum.de)).
* The [**TUM Ethics Committee**](https://www.tum.de/en/about-tum/organization/ethics-committee) for ethics votes.
* The **TUM Ombudspersons for Research** for confidential advice on good research practice and for suspected academic misconduct. They are listed on the page of the [**TUM Compliance Office**](https://www.tum.de/en/about-tum/goals-and-values/tum-compliance-office), which is responsible for the rules themselves: the [TUM Code of Conduct for Research](https://mediatum.ub.tum.de/1771740) and the [TUM bylaw on good scientific practice (TUM-SGwP)](https://mediatum.ub.tum.de/1639344).

**External**

* [**RDMkit: Ethical aspects**](https://rdmkit.elixir-europe.org/ethics): which aspects of research data management raise ethical issues and how to identify the applicable regulations, with a focus on the life sciences.
* [**UNESCO Recommendation on the Ethics of Artificial Intelligence**](https://www.unesco.org/en/artificial-intelligence/recommendation-ethics)
* [**ODI Data Ethics Canvas**](https://theodi.org/insights/tools/the-data-ethics-canvas-2021/): a one-page worksheet for identifying ethical issues in a data project.
