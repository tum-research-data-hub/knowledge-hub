import React from 'react';
import Footer from '@theme-original/DocItem/Footer';
import {DocAuthorsProvider} from '@site/src/components/DocAuthors';

// Makes the doc's front-matter authors available to the LastUpdated wrapper,
// which renders them above the "Last updated" line.
export default function FooterWrapper(props) {
  return (
    <DocAuthorsProvider>
      <Footer {...props} />
    </DocAuthorsProvider>
  );
}
