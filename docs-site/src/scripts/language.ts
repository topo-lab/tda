/**
 * The reader's language: the language switch (LanguageSwitch.astro, in the header and in the mobile menu) and every
 * language tab (`<Tabs syncKey="language">`) set it for the whole site. It is kept on <html data-lang> (what src/styles/language.css shows), in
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
  checkOptions(lang);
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

/** The switches' menus: the current language is the checked item. */
function checkOptions(lang: Lang) {
  for (const option of document.querySelectorAll<HTMLElement>("[data-lang-option]"))
    option.setAttribute("aria-checked", String(option.dataset.langOption === lang));
}

/**
 * Each switch: its button opens the menu (the WAI-ARIA menu button), the arrow keys, Home and End move in it,
 * Enter, Space or a click chooses, Escape, Tab or a click elsewhere closes it.
 */
for (const root of document.querySelectorAll<HTMLElement>("[data-lang-switch]")) {
  const button = root.querySelector<HTMLButtonElement>("button[aria-haspopup]")!;
  const menu = root.querySelector<HTMLElement>('[role="menu"]')!;
  const options = [...menu.querySelectorAll<HTMLButtonElement>("[data-lang-option]")];
  const isOpen = () => !menu.hidden;
  const close = (focusButton: boolean) => {
    if (!isOpen()) return;
    menu.hidden = true;
    button.setAttribute("aria-expanded", "false");
    if (focusButton) button.focus();
  };
  const open = (focus: "current" | "first" | "last" = "current") => {
    menu.hidden = false;
    button.setAttribute("aria-expanded", "true");
    const index =
      focus === "first"
        ? 0
        : focus === "last"
          ? options.length - 1
          : Math.max(
              0,
              options.findIndex((o) => o.dataset.langOption === current()),
            );
    options[index]!.focus();
  };
  button.addEventListener("click", () => (isOpen() ? close(false) : open()));
  button.addEventListener("keydown", (event) => {
    if (event.key === "ArrowDown" || event.key === "ArrowUp") {
      event.preventDefault();
      open(event.key === "ArrowDown" ? "current" : "last");
    }
  });
  menu.addEventListener("keydown", (event) => {
    const at = options.indexOf(document.activeElement as HTMLButtonElement);
    const move = (i: number) => options[(i + options.length) % options.length]!.focus();
    if (event.key === "ArrowDown") move(at + 1);
    else if (event.key === "ArrowUp") move(at - 1);
    else if (event.key === "Home") move(0);
    else if (event.key === "End") move(options.length - 1);
    else if (event.key === "Escape") close(true);
    else if (event.key === "Tab") return close(false);
    else return;
    event.preventDefault();
  });
  for (const option of options)
    option.addEventListener("click", () => {
      close(true);
      setLanguage(option.dataset.langOption as Lang);
    });
  document.addEventListener("pointerdown", (event) => {
    if (isOpen() && !root.contains(event.target as Node)) close(false);
  });
}
checkOptions(current());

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
