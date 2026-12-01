/**
 * The reader's language: the language switch (LanguageSwitch.astro, in the header and in the mobile menu) and every
 * language tab (`<Tabs syncKey="language">`) set it for the whole site. The switch shows whatever <html data-lang>
 * holds; it asks for a change with the `topolab-docs:language` event. It is kept on <html data-lang> (what src/styles/language.css shows), in
 * localStorage (the head script of Head.astro reads it on the next page), in Starlight's own key for its synced
 * tabs, and in the URL's `?lang=` when the page was opened with one. The block at the top of the window stays
 * where it is while the page changes above it.
 */
const LANGS = ["javascript", "python", "rust", "all"] as const;
type Lang = (typeof LANGS)[number];
const KEY = "topolab-docs:language";
const LABEL: Record<Lang, string | undefined> = {
  javascript: "JavaScript",
  python: "Python",
  rust: "Rust",
  all: undefined,
};
const BY_LABEL = new Map(Object.entries(LABEL).map(([lang, label]) => [label, lang as Lang]));

const current = (): Lang => (document.documentElement.dataset.lang as Lang) ?? "javascript";

/** The first element of the page content whose bottom is below the header, and its top. */
function anchor(): { el: Element; top: number } | null {
  const header = document.querySelector(".header")?.getBoundingClientRect().bottom ?? 0;
  for (const el of document.querySelectorAll(
    ".sl-markdown-content > *, .sl-markdown-content .lang-block, h1",
  )) {
    const box = el.getBoundingClientRect();
    if (box.height > 0 && box.bottom > header) return { el, top: box.top };
  }
  return null;
}

/** The synced tabs' selected tab follows the language (for the tabs that have it; the others show JavaScript). */
function syncTabs(lang: Lang) {
  for (const tabs of document.querySelectorAll<HTMLElement>('starlight-tabs[data-sync-key="language"]')) {
    const all = [...tabs.querySelectorAll<HTMLAnchorElement>('[role="tab"]')];
    const panels = [...tabs.querySelectorAll<HTMLElement>(':scope > [role="tabpanel"]')];
    let index = all.findIndex((t) => t.textContent?.trim() === LABEL[lang]);
    if (index < 0) index = all.findIndex((t) => t.textContent?.trim() === "JavaScript");
    if (index < 0) continue;
    all.forEach((tab, i) => {
      tab.setAttribute("aria-selected", String(i === index));
      if (i === index) tab.removeAttribute("tabindex");
      else tab.setAttribute("tabindex", "-1");
      // Every panel is in the page under All; one otherwise (the stylesheet decides what shows).
      if (panels[i]) panels[i].hidden = lang !== "all" && i !== index;
    });
  }
}

export function setLanguage(lang: Lang, { keep }: { keep?: Element } = {}) {
  if (!LANGS.includes(lang)) return;
  const before = keep ? { el: keep, top: keep.getBoundingClientRect().top } : anchor();
  // The page keeps its own place below; the browser's scroll anchoring would move it a second time.
  const root = document.documentElement;
  root.style.overflowAnchor = "none";
  document.documentElement.dataset.lang = lang;
  try {
    localStorage.setItem(KEY, lang);
    if (LABEL[lang]) localStorage.setItem("starlight-synced-tabs__language", LABEL[lang]!);
  } catch {}
  const url = new URL(location.href);
  if (url.searchParams.has("lang")) {
    url.searchParams.set("lang", lang);
    history.replaceState(history.state, "", url);
  }
  // The table of contents' API names (TwoColumnContent.astro), and the mobile one's current entry.
  const shown = document.querySelector("mobile-starlight-toc .display-current");
  for (const a of document.querySelectorAll<HTMLAnchorElement>("a[data-toc-js]")) {
    const text = lang === "python" ? a.dataset.tocPy! : a.dataset.tocJs!;
    const span = a.querySelector("span") ?? a;
    if (shown && shown.textContent === span.textContent) shown.textContent = text;
    span.textContent = text;
  }
  syncTabs(lang);
  if (before)
    window.scrollBy({ top: before.el.getBoundingClientRect().top - before.top, behavior: "instant" });
  requestAnimationFrame(() => root.style.removeProperty("overflow-anchor"));
}

// The language switch (LanguageSwitch.astro, src/scripts/language-switch.ts) asks for a language.
document.addEventListener("topolab-docs:language", (event) =>
  setLanguage((event as CustomEvent<{ lang: Lang }>).detail.lang),
);

// A language tab chosen by click or by the arrow keys: Starlight has switched the tab; the site follows.
for (const type of ["click", "keydown"] as const) {
  document.addEventListener(type, (event) => {
    const tab = (event.target as Element | null)?.closest?.(
      'starlight-tabs[data-sync-key="language"] [role="tab"]',
    );
    if (!tab) return;
    queueMicrotask(() => {
      const selected = tab.closest("[role=tablist]")?.querySelector('[aria-selected="true"]');
      const lang = BY_LABEL.get(selected?.textContent?.trim());
      if (lang && lang !== current()) setLanguage(lang, { keep: tab.closest("starlight-tabs") ?? undefined });
    });
  });
}

// Another window chose a language.
window.addEventListener("storage", (event) => {
  if (event.key === KEY && event.newValue && event.newValue !== current())
    setLanguage(event.newValue as Lang);
});

syncTabs(current());
