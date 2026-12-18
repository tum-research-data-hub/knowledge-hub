import React from 'react';
import LastUpdated from '@theme-original/LastUpdated';
import {useDocAuthors, formatAuthors} from '@site/src/components/DocAuthors';
import styles from './styles.module.css';

// Shows the doc's authors directly above "Last updated on …". Inherits the
// column's alignment and italic/small text from the footer's meta row.
export default function LastUpdatedWrapper(props) {
  const authors = useDocAuthors();
  return (
    <>
      {authors.length > 0 && (
        <div className={styles.authors}>{formatAuthors(authors)}</div>
      )}
      <LastUpdated {...props} />
    </>
  );
}
