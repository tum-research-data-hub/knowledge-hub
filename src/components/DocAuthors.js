import React, {createContext, useContext} from 'react';
import {useDoc} from '@docusaurus/plugin-content-docs/client';

// Authors of the current doc, read from the `authors` front-matter field.
// Provided by the DocItem/Footer wrapper and rendered by the LastUpdated
// wrapper, so the list sits in the footer's "Last updated" column.
const DocAuthorsContext = createContext([]);

// Accepts a single name or a list of names; anything else is ignored.
function useFrontMatterAuthors() {
  const {frontMatter} = useDoc();
  const raw = frontMatter.authors;
  const list = Array.isArray(raw) ? raw : [raw];
  return list
    .filter((name) => typeof name === 'string')
    .map((name) => name.trim())
    .filter(Boolean);
}

export function DocAuthorsProvider({children}) {
  const authors = useFrontMatterAuthors();
  return (
    <DocAuthorsContext.Provider value={authors}>
      {children}
    </DocAuthorsContext.Provider>
  );
}

// Empty outside docs (e.g. Markdown pages), so nothing is rendered there.
export function useDocAuthors() {
  return useContext(DocAuthorsContext);
}

const listFormat = new Intl.ListFormat('en', {style: 'long', type: 'conjunction'});

export function formatAuthors(authors) {
  return `${authors.length === 1 ? 'Author' : 'Authors'}: ${listFormat.format(authors)}`;
}
