---
title: Legal Aspects
slug: /general-knowledge/legal-aspects
sidebar_position: 3
---

:::caution Draft, not legal advice
This page is a first draft and has not yet been reviewed by the TUM Legal Office or the TUM Data Protection Officer. It gives orientation only and does not replace legal advice. If you notice errors, please [contact us](mailto:rdhub@mdsi.tum.de).
:::

# **Legal Aspects**

Legal questions are **easiest to solve before data is collected and hardest after it has been shared**. This page gives an overview of the areas of law that most often affect data-focused research at a German university. The questions that go beyond legal compliance are covered under [Data & Research Ethics](/general-knowledge/ethics).

**Start here:** The TUM Research Data Hub and the University Library maintain two handouts that go into more detail and should be your first reference:

* [Legal Aspects of Research Data Management (PDF)](https://mediatum.ub.tum.de/doc/1711145/1711145.pdf)
* [Information on Licenses for Published Scientific Data and Software Programs (PDF)](https://mediatum.ub.tum.de/doc/1711141/1711141.pdf)

## **1\. Quick Check**

| If your project involves ... | ... then look at |
|---|---|
| Data about identifiable people (participants, patients, users, employees) | [Data protection](#2-data-protection-personal-data) |
| Photos, video or voice recordings of people, including public face datasets | [Images, audio and video of people](#images-audio-and-video-of-people) |
| Data, text, images or software created by others | [Copyright](#3-copyright-and-related-rights) and the licence of the source |
| Publishing your own data or code | [Licences](#4-licences-for-data-and-software) |
| Industry partners, external data providers, or material from other labs | [Contracts](#5-contracts-and-agreements) |
| Results with commercial potential | [Inventions and patents](#6-inventions-and-patents) |
| International collaboration in security-relevant fields | [Export control](#7-export-control-and-dual-use) |
| Developing or using AI systems | [AI regulation](#8-ai-regulation) |

## **2\. Data Protection (Personal Data)**

The EU **General Data Protection Regulation (GDPR)** applies whenever data relates to an identified or identifiable living person. As a public body of the Free State of Bavaria, TUM is additionally subject to the **Bavarian Data Protection Act (BayDSG)**; the Federal Data Protection Act (BDSG) is mainly relevant for non-public partners.

Key points for researchers:

* **Legal basis.** Processing personal data needs a legal basis (Art. 6 GDPR). In research this is often informed consent, which must name the purposes, including planned archiving, sharing and reuse. For a Bavarian public university, the performance of its research task in the public interest can also serve as the basis (Art. 6(1)(e) GDPR together with Art. 4 BayDSG), for example when existing data is reused and consent cannot be obtained. Which basis fits is a question for the Data Protection Officer.
* **Special categories.** Health, genetic and biometric data, as well as data on ethnic origin, political opinions or religion, are specially protected (Art. 9 GDPR). Without explicit consent, research use relies on the research exemption in Art. 9(2)(j) GDPR, which requires the safeguards of Art. 89(1) GDPR, such as data minimisation, pseudonymisation and access restrictions. Bavarian law implements this for research in Art. 25 BayDSG.
* **Data you did not collect yourself.** When personal data comes from a third party or a public dataset, the people concerned normally have to be informed. For research, Art. 14(5)(b) GDPR waives this if informing them is impossible or would require disproportionate effort, provided the safeguards above are in place and documented.
* **Pseudonymised is not anonymous.** Pseudonymised data (identifiers replaced by a key) is still personal data. Only data that can no longer be linked to a person with reasonable effort is anonymous and falls outside the GDPR. For rich datasets, true anonymisation is hard to achieve.
* **Data minimisation and storage limitation.** Collect only what the research question needs and define when data will be deleted or anonymised.
* **Documentation.** Processing activities must be recorded; high-risk processing (e.g. large-scale health or genetic data) requires a data protection impact assessment (DPIA).
* **Transfers outside the EU/EEA** need additional safeguards (Chapter V GDPR). This includes storing data with non-European cloud providers, entering data into external AI services, and sending data to collaborators at institutions outside the EU.

### **Images, Audio and Video of People**

Photographs, videos and voice recordings of identifiable people are personal data, even when they come from a published research dataset. Typical cases are face datasets for computer vision, recorded interviews, and user studies.

* **A dataset licence does not cover the people shown.** A licence such as CC BY 4.0 grants rights under copyright only. It says nothing about whether the depicted persons consented, and it does not replace a legal basis under the GDPR. Check the dataset's documentation for how consent was obtained; many web-scraped datasets have none.
* **Terms of use can be stricter than the licence.** Dataset providers often restrict redistribution, modification, or upload to cloud-based services, which includes most external AI services. See [Contracts and Agreements](#5-contracts-and-agreements). If the terms do not answer your question, ask the provider in writing.
* **Images can reveal special categories.** Faces can reveal ethnic origin or health conditions, and they become biometric data when processed to identify individuals. Plan for the stricter rules on special categories.
* **Edited images usually remain personal data.** Cropping, restyling or otherwise altering a photo does not anonymise it while the person stays recognisable. Whether altered images of real people may be published is legally unsettled; treat it as not permitted unless consent or the provider's terms clearly cover it.
* **Publishing is a separate step from analysing.** Using images internally for an analysis is easier to justify than showing them. Reproducing recognisable faces in figures, supplements or per-image result tables additionally touches the right to one's own image (in Germany §§ 22, 23 Kunsturhebergesetz, KUG). Prefer aggregate results, or use images of people who explicitly consented to publication.
* **Synthetic images are not automatically free of these issues.** If you state that generated faces do not resemble real individuals, support it, for example with a nearest-neighbour comparison against the training or source data. Check the terms of the generating service regarding redistribution, and give your own dataset an explicit licence.
* **Appearance-based inferences are sensitive.** Studies that derive judgements about people from their appearance can produce stigmatising output. Obtain an ethics vote early; see [Data & Research Ethics](/general-knowledge/ethics).
* **Document the data flow.** For each dataset, record where it comes from, what its licence and terms allow, where it is processed (including external services and collaborators), and what is published. Together with a data protection impact assessment (DPIA), this is the basis for the Data Protection Officer's assessment and a good answer to reviewers' questions. In a publication, name the specific terms and regulations that constrain your data instead of referring to "privacy concerns" in general.

**Contact early:** the [Research Data Hub](https://web.tum.de/researchdata/hub/) for initial assessment, or [TUM Data Protection Officer](https://www.datenschutz.tum.de/) for specific questions on your dataset. For infrastructure suitable for sensitive data, see [Computing Infrastructure](/general-knowledge/infrastructure).

## **3\. Copyright and Related Rights**

* **Raw data and facts are generally not protected by copyright**, because copyright requires a personal intellectual creation. Photographs, texts, drawings, software code and creative visualisations usually are protected.
* **Databases** can be protected in two ways under the German Copyright Act (UrhG): as a creative compilation, and through the *sui generis* database right, which protects the substantial investment of the database maker against extraction of substantial parts.
* **Text and data mining** for scientific research is permitted on lawfully accessible works (§ 60d UrhG). Copies may be kept for verification, but the mined corpus may not simply be republished.
* **Who holds the rights?** For works created as part of employment, usage rights often lie with the employer; for professors and independent research, usually with the researchers themselves. For software written by employees, the economic rights belong to the employer. Clarify this in collaborations before publishing.
* **Absence of protection is not a licence.** Because the legal status of data differs between countries, publish data with an explicit licence or waiver so that others know what they may do.

## **4\. Licences for Data and Software**

A licence tells others what they are allowed to do with your work. Without one, reuse is legally uncertain and careful users will not touch your data.

| What | Common choices | Notes |
|---|---|---|
| **Research data** | CC0 (waiver), CC BY 4.0 (attribution) | Prefer these two. Avoid NC (non-commercial) and ND (no derivatives) variants: they block legitimate reuse, e.g. integration into databases. |
| **Databases** | CC0, CC BY 4.0, ODbL | Creative Commons licences from version 4.0 also cover the database right. |
| **Software and scripts** | MIT, BSD, Apache 2.0 (permissive); GPL (copyleft) | Do not use Creative Commons licences for code. Check that the licences of your dependencies are compatible. |
| **Text, figures, teaching material** | CC BY 4.0, CC BY-SA 4.0 | |

Before you apply a licence: make sure you hold the rights (co-authors, employer, third-party content), check funder and repository requirements, and remember that a licence cannot be revoked for copies already distributed.

When **reusing** data or code, the licence of the source applies. No licence means no permission: ask the authors. See also [Reuse First](/general-knowledge/reuse-first).

Tools: [Creative Commons License Chooser](https://chooser-beta.creativecommons.org/), [choosealicense.com](https://choosealicense.com/) for software.

## **5\. Contracts and Agreements**

Many restrictions on data come from contracts, not from statute. Read them before you plan to publish.

* **Cooperation and consortium agreements** (industry projects, EU projects) define ownership of results, confidentiality and publication rules.
* **Data use / data transfer agreements (DUA, DTA)** regulate what you may do with data received from others, e.g. from biobanks, companies or controlled-access archives.
* **Material transfer agreements (MTA)** do the same for physical samples and often extend to data derived from them.
* **Terms of use** of databases, web services and APIs can restrict bulk download, redistribution or commercial use, even when the content itself is not copyrighted.
* **Non-disclosure agreements (NDA)** can prevent publication of data altogether.

Contracts are signed by TUM, not by individual researchers. Involve the TUM Legal Office or TUM ForTe before you agree to terms.

## **6\. Inventions and Patents**

A publication, including a dataset, a preprint or a public code repository, destroys the novelty that a patent requires. If your results could be an invention, file an invention disclosure with TUM before publishing. Under the German Employee Inventions Act, inventions made in the course of employment must be reported to the employer.

## **7\. Export Control and Dual Use**

EU and German export control law covers not only goods but also the transfer of software, technology and technical knowledge, including by e-mail, cloud upload or giving access to a repository. It is relevant for listed dual-use items (EU Dual-Use Regulation 2021/821), for sanctioned countries, organisations and persons, and for security-relevant research fields. Fundamental research and information already in the public domain are largely exempt, but the boundaries are not always obvious. When in doubt, ask the TUM export control contact before sharing.

## **8\. AI Regulation**

The EU **AI Act** (Regulation (EU) 2024/1689) regulates AI systems according to risk.

* **Research is largely exempt.** The Act does not apply to AI systems and models developed and put into service solely for scientific research and development (Art. 2(6)), nor to research, testing and development before a system is placed on the market (Art. 2(8)). The academic evaluation of existing third-party models generally falls under this exemption.
* **The exemption ends with deployment.** As soon as a system is placed on the market or put into service, e.g. as a clinical decision-support tool, the Act applies in full.
* **Know the prohibited practices (Art. 5).** They include building facial recognition databases through untargeted scraping of facial images, social scoring, and biometric categorisation that infers sensitive characteristics. Research close to these areas should state explicitly why it does not fall under them, for example because results have no effect on the individuals concerned.
* **The AI Act does not replace other law.** Data protection law continues to apply in full (Art. 2(7)) and is usually the stricter constraint in research; see [Data protection](#2-data-protection-personal-data). Copyright law applies to training data, and prompts sent to external AI services are a data transfer.

## **9\. Domain-Specific Legal Aspects**

* **Bioinformatics:** [Legal Aspects in Bioinformatics](/domain-knowledge/bioinformatics/legal-aspects) (Nagoya Protocol, human genetic data, genetic engineering, database licences)
* **Medical & Clinical:** see the [Medical & Clinical introduction](/domain-knowledge/medical-clinical/introduction) and [metadata standards](/domain-knowledge/medical-clinical/metadata-standards) for consent and privacy standards

## **Further Information**

* [TUM Research Data Hub: Publish & Share Data](https://web.tum.de/en/researchdata/support-information/publish-share-data/) and [Reuse Data](https://web.tum.de/en/researchdata/support-information/reuse-data/)
* RDMkit: [Licensing](https://rdmkit.elixir-europe.org/licensing), [GDPR compliance](https://rdmkit.elixir-europe.org/gdpr_compliance), [Data sensitivity](https://rdmkit.elixir-europe.org/data_sensitivity)
* [forschungsdaten.info: Rechte und Pflichten](https://forschungsdaten.info/themen/rechte-und-pflichten/) (German)
