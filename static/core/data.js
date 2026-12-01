// Loading the static data tables. The core never reads files itself: the page passes a fetch-based
// reader, the Node CLI an fs-based one, so the same modules run in both.
export const DATA_FILES = {
  variants: 'cas12a_variants.json',
  rules: 'attribution_rules.json',
  templates: 'templates.json',
  example: 'example.json',
};

/** read(name) -> Promise<parsed JSON>. Returns { variants, rules, templates, example }. */
export async function loadData(read) {
  const entries = await Promise.all(Object.entries(DATA_FILES).map(async ([k, f]) => [k, await read(f)]));
  return Object.fromEntries(entries);
}
