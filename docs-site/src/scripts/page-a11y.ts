/**
 * Keyboard fixes that sit on top of Starlight without forking it: the skip target, focus return
 * when the menu or search closes, the search button's name matching its visible shortcut, and
 * keyboard access to scrollable tables and code blocks.
 */
import { onEveryPage } from "./page-load.ts";

/** The skip target, and focus back on the menu or search button when the menu or search closes. */
function setUpPage() {
  const main = document.querySelector("main");
  if (main instanceof HTMLElement) {
    if (!main.id) main.id = "main-content";
    if (!main.hasAttribute("tabindex")) main.setAttribute("tabindex", "-1");
  }

  const menuButton = document.querySelector("button.sl-menu-button");
  document.getElementById("starlight__sidebar")?.addEventListener("toggle", (event) => {
    if (!("newState" in event) || !("oldState" in event)) return;
    if (event.newState !== "closed" || event.oldState !== "open") return;
    if (!(menuButton instanceof HTMLElement)) return;
    if (getComputedStyle(menuButton).display === "none") return;
    menuButton.focus();
  });

  const searchButton = document.querySelector("button[data-open-modal]");
  document.querySelector("site-search dialog")?.addEventListener("close", () => {
    if (searchButton instanceof HTMLElement) searchButton.focus();
  });
}

/** The visible shortcut (⌘ K / Ctrl K) has to be part of the button's accessible name. */
function syncSearchName() {
  const searchButton = document.querySelector("button[data-open-modal]");
  if (!(searchButton instanceof HTMLElement)) return;
  const kbd = searchButton.querySelector("kbd");
  if (!(kbd instanceof HTMLElement) || getComputedStyle(kbd).display === "none") return;
  const shortcut = kbd.innerText.replace(/\s+/g, " ").trim();
  if (shortcut) searchButton.setAttribute("aria-label", `Search ${shortcut}`);
}

function headingBefore(table: HTMLElement): string {
  let node: Element | null = table;
  while (node) {
    let sibling = node.previousElementSibling;
    while (sibling) {
      if (/^H[1-6]$/.test(sibling.tagName) && sibling.textContent?.trim()) {
        return sibling.textContent.trim().replace(/\s+/g, " ");
      }
      const nested = sibling.querySelector("h1, h2, h3, h4, h5, h6");
      if (nested?.textContent?.trim()) return nested.textContent.trim().replace(/\s+/g, " ");
      sibling = sibling.previousElementSibling;
    }
    node = node.parentElement;
    if (!node || node.tagName === "MAIN" || node.tagName === "BODY") break;
  }
  return "Data table";
}

function markScrollableTables() {
  document.querySelectorAll("table").forEach((node) => {
    if (!(node instanceof HTMLTableElement)) return;
    const overflows = node.scrollWidth > node.clientWidth + 1 || node.scrollHeight > node.clientHeight + 1;
    if (!overflows) return;
    if (!node.hasAttribute("tabindex")) node.setAttribute("tabindex", "0");
    if (
      !node.querySelector("caption") &&
      !node.hasAttribute("aria-label") &&
      !node.hasAttribute("aria-labelledby")
    ) {
      const heading = headingBefore(node);
      node.setAttribute("aria-label", /table/i.test(heading) ? heading : `${heading} table`);
    }
  });
}

/** Expressive Code sets role=region on an overflowing pre and leaves it unnamed. */
function nameCodeRegions() {
  const seen = new Map<string, number>();
  document.querySelectorAll('pre[role="region"]').forEach((node) => {
    if (!(node instanceof HTMLElement)) return;
    if (!node.hasAttribute("tabindex")) node.setAttribute("tabindex", "0");
    if (node.hasAttribute("aria-label") || node.hasAttribute("aria-labelledby")) return;
    const caption = node
      .closest("figure")
      ?.querySelector("figcaption")
      ?.textContent?.replace(/\s+/g, " ")
      .trim();
    const lang = node.getAttribute("data-language");
    const base = caption || (lang ? `${lang} code` : "Code");
    const count = (seen.get(base) ?? 0) + 1;
    seen.set(base, count);
    node.setAttribute("aria-label", count === 1 ? base : `${base} (${count})`);
  });
}

function markScrollableRegions() {
  markScrollableTables();
  nameCodeRegions();
}

onEveryPage("a11y", () => {
  setUpPage();
  syncSearchName();
  requestAnimationFrame(syncSearchName);
  markScrollableRegions();
  window.setTimeout(markScrollableRegions, 600);
});
window.addEventListener("resize", () => requestAnimationFrame(markScrollableRegions));
document.addEventListener("toggle", (event) => {
  if (event.target instanceof HTMLDetailsElement) markScrollableRegions();
});
