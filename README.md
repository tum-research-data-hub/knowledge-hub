# TUM Data Knowledge Hub

This repository contains the source of the [TUM Data Knowledge Hub](https://tum-research-data-hub.github.io/knowledge-hub/), an open, version-controlled documentation platform for data-focused research at the Technical University of Munich (TUM).

## Who is behind it

The Knowledge Hub is maintained by the [TUM Research Data Hub](https://web.tum.de/en/researchdata/hub/) (RDHub), a collaboration between the [TUM University Library](https://www.ub.tum.de/en) and the [Munich Data Science Institute (MDSI)](https://www.mdsi.tum.de/en/mdsi/home/). The RDHub is TUM's central point of contact for research data management: it offers consulting, training, infrastructure and data stewards for research projects.

The RDHub follows a hybrid data-steward model. Its data stewards work embedded in funded research projects and, at the same time, turn the experience they gain there into guidance for the whole university. The Knowledge Hub is the main output of that second role: it extends general research data management knowledge with domain-specific material and worked use cases written by the people who support these projects. The model is described in:

> Dröst, F. & Koch, D. (2026). *Bridging RDM and Data Science: TUM's hybrid stewardship model, from project to platform.* Poster. Zenodo. https://doi.org/10.5281/zenodo.22876710

## Aims

- Give researchers a starting point for the practical side of data-focused research: data types and formats, metadata, storage and computing infrastructure, tools, workflows, repositories, ethics and legal aspects
- Complement this general knowledge with domain-specific sections (currently bioinformatics, geospatial and Earth observation, chemistry and materials, simulation and modelling, medical and clinical data, high energy physics), each with data types, metadata standards, repositories, use cases and a glossary
- Make TUM- and LRZ-specific services easy to find and choose between
- Point to curated resources first (TUM Research Data Hub, University Library) and to external knowledge bases such as [RDMkit](https://rdmkit.elixir-europe.org/) instead of duplicating them
- Keep the content open and reviewable: every page can be edited and discussed through this repository
- **Infrastructure showcase:** real TUM research projects and the infrastructure they combine (e.g. LRZ Linux Cluster, AI Systems, Data Science Storage, Compute Cloud, Terrabyte, GitLab, eLabFTW, DataTagger, mediaTUM), with how access was obtained, how long the set-up took, and the limits encountered. The first entry describes the collaborative research centre TRR 356 PlantMicrobe; further projects will follow.

## Contact

- **Questions about the Knowledge Hub or its content:** [rdhub@mdsi.tum.de](mailto:rdhub@mdsi.tum.de)
- **General research data management support at TUM**, including consulting sessions and office hours: [researchdata@tum.de](mailto:researchdata@tum.de)
- **About the team and its services:** [TUM Research Data Hub: About](https://web.tum.de/en/researchdata/about/)

## Contributing

Corrections and additions are welcome, from TUM members and from outside. Use the "Edit this page" link at the bottom of any page, open an issue, or send a pull request. If a research group, tool or resource is missing, an e-mail to the address above is enough.

## Local development

The site is built with [Docusaurus](https://docusaurus.io/) and deployed to GitHub Pages by the workflow in `.github/workflows/deploy.yml` on every push to `main`.

```bash
npm ci
```

```bash
npm start
```

This starts a local development server and opens a browser window. Most changes are reflected live without restarting the server.

```bash
npm run build
```

This generates the static site in `build/`. The build fails on broken internal links, so run it before opening a pull request.
