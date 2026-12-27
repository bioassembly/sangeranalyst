// Test reporter for GitHub Actions: each failed test becomes an annotation on the run page.
const escape = text => String(text).replaceAll('%', '%25').replaceAll('\r', '').replaceAll('\n', '%0A');
const property = text => escape(text).replaceAll(':', '%3A').replaceAll(',', '%2C');

export default async function* annotations(events) {
  for await (const { type, data } of events) {
    // A file that contains a failed test is reported too. The test itself says more.
    if (type !== 'test:fail' || data.details.error?.failureType === 'subtestsFailed') continue;
    const cause = data.details.error?.cause ?? data.details.error;
    yield `::error title=${property(data.name)}::${escape(String(cause?.stack || cause || 'failed').slice(0, 3000))}\n`;
  }
}
