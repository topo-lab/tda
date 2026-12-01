/**
 * The reader's language: the language switch (LanguageSwitch.astro, in the header and in the mobile menu) and every
 * language tab (`<Tabs syncKey="language">`) set it for the whole site. The switch shows whatever <html data-lang>
 * holds; it asks for a change with the `topolab-docs:language` event. It is kept on <html data-lang> (what
 * src/styles/language.css shows), in localStorage (the head script of Head.astro reads it on the next page), in
 * Starlight's own key for its synced tabs, and in the URL's `?lang=` when the page was opened with one. The block at
 * the top of the window stays where it is while the page changes above it.
 *
 * An API reference entry has a heading per language, each with the name in that language as its anchor. A link to
 * the anchor of another language's name (or to an entry the language does not have) lands on the entry's heading in
 * the language shown, or on its section, which says why the language lacks it.
 */
import { onEveryPage } from "./page-load.ts";

const LANGS = ["typescript", "python", "rust"] as const;
type Lang = (typeof LANGS)[number];
const KEY = "topolab-docs:language";
const LABEL: Record<Lang, string> = { typescript: "TypeScript", python: "Python", rust: "Rust" };
const BY_LABEL = new Map(Object.entries(LABEL).map(([lang, label]) => [label, lang as Lang]));

const current = (): Lang => (document.documentElement.dataset.lang as Lang) ?? "typescript";

/** The first element of the page content whose bottom is below the header, and its top. */
function anchor(): { el: Element; top: number } | null {
  const header = document.querySelector(".header")?.getBoundingClientRect().bottom ?? 0;
  for (const el of document.querySelectorAll(
    ".sl-markdown-content > *, .sl-markdown-content .lang-block, .sl-markdown-content .ref-entry > *, h1",
  )) {
    const box = el.getBoundingClientRect();
    if (box.height > 0 && box.bottom > header) return { el, top: box.top };
  }
  return null;
}

/** The synced tabs' selected tab follows the language (for the tabs that have it; the others show TypeScript). */
function syncTabs(lang: Lang) {
  for (const tabs of document.querySelectorAll<HTMLElement>('starlight-tabs[data-sync-key="language"]')) {
    const all = [...tabs.querySelectorAll<HTMLAnchorElement>('[role="tab"]')];
    const panels = [...tabs.querySelectorAll<HTMLElement>(':scope > [role="tabpanel"]')];
    let index = all.findIndex((t) => t.textContent?.trim() === LABEL[lang]);
    if (index < 0) index = all.findIndex((t) => t.textContent?.trim() === LABEL.typescript);
    if (index < 0) continue;
    all.forEach((tab, i) => {
      tab.setAttribute("aria-selected", String(i === index));
      if (i === index) tab.removeAttribute("tabindex");
      else tab.setAttribute("tabindex", "-1");
      if (panels[i]) panels[i].hidden = i !== index;
    });
  }
}

const shown = (el: Element) => el.getClientRects().length > 0;

/**
 * The element the URL's fragment means in the language shown: the element itself when it is shown; else, in an
 * API reference entry, the entry's heading in this language, or the heading of the entry's section.
 */
function target(): Element | null {
  const id = decodeURIComponent(location.hash.slice(1));
  const el = id ? document.getElementById(id) : null;
  if (!el || shown(el)) return null;
  const entry = el.closest(".ref-entry");
  if (!entry) return null;
  const heading = [...entry.querySelectorAll("h3")].find(shown);
  if (heading) return heading;
  for (let at = entry.previousElementSibling; at; at = at.previousElementSibling) {
    const h2 = at.matches("h2") ? at : at.querySelector("h2");
    if (h2 && shown(h2)) return h2;
  }
  return document.querySelector("h1");
}

function reveal() {
  target()?.scrollIntoView({ behavior: "instant" });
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
    localStorage.setItem("starlight-synced-tabs__language", LABEL[lang]);
  } catch {}
  const url = new URL(location.href);
  if (url.searchParams.has("lang")) {
    url.searchParams.set("lang", lang);
    history.replaceState(history.state, "", url);
  }
  syncTabs(lang);
  // An element the block in view holds may be in another language only: keep the nearest one shown.
  if (before) {
    const el = shown(before.el) ? before.el : (before.el.closest(".ref-entry") ?? before.el);
    window.scrollBy({ top: el.getBoundingClientRect().top - before.top, behavior: "instant" });
  }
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
      const lang = BY_LABEL.get(selected?.textContent?.trim() ?? "");
      if (lang && lang !== current()) setLanguage(lang, { keep: tab.closest("starlight-tabs") ?? undefined });
    });
  });
}

// Another window chose a language.
window.addEventListener("storage", (event) => {
  if (event.key === KEY && event.newValue && event.newValue !== current())
    setLanguage(event.newValue as Lang);
});

/** The names `?lang=` takes, as Head.astro's first script reads them. */
const NAMES: Record<string, Lang> = {
  typescript: "typescript",
  ts: "typescript",
  javascript: "typescript",
  js: "typescript",
  all: "typescript",
  python: "python",
  py: "python",
  rust: "rust",
  rs: "rust",
};

// A page change puts the new page's <html> attributes on the document: the language goes back on before it
// paints, the new address's `?lang=` first, as on a first visit.
document.addEventListener("astro:after-swap", () => {
  let lang = NAMES[(new URLSearchParams(location.search).get("lang") ?? "").toLowerCase()];
  try {
    if (lang) localStorage.setItem(KEY, lang);
    else lang = NAMES[localStorage.getItem(KEY) ?? ""];
  } catch {}
  document.documentElement.dataset.lang = lang ?? "typescript";
});

onEveryPage("language", () => {
  // A `?lang=` of an earlier or another name (javascript, js, py, all) is written as the language's name.
  const url = new URL(location.href);
  if (url.searchParams.has("lang") && url.searchParams.get("lang") !== current()) {
    url.searchParams.set("lang", current());
    history.replaceState(history.state, "", url);
  }
  syncTabs(current());
  reveal();
});
window.addEventListener("hashchange", reveal);
