(() => {
  "use strict";
  const form = document.querySelector(".param-toolbar");
  const input = document.querySelector("#param-search");
  const status = document.querySelector("#param-status");
  if (!form || !input || !status) return;

  const normalize = text => text.normalize("NFKC").toLowerCase().trim();
  const all = (root, selector) => [...root.querySelectorAll(selector)];
  const parts = all(document, ".param-part");
  const links = all(document, ".param-index a");
  const groups = all(document, ".param-group").map(section => {
    const scope = section.dataset.scope;
    const tables = all(section, ".table-scroll").map(table => {
      const sub = table.closest(".param-subsection")?.querySelector("h4").textContent || "";
      const rows = all(table, "tbody tr").map(row => ({
        row, name: normalize([scope, sub, row.textContent].join(" "))
      }));
      return {table, rows};
    });
    const notes = all(section, ".param-subsection").filter(s => !s.querySelector("table"));
    return {section, tables, notes, text: normalize(scope + " " + section.textContent)};
  });

  function filter() {
    const terms = normalize(input.value).split(/\s+/u).filter(Boolean);
    const matches = text => terms.every(term => text.includes(term));
    let count = 0, sections = 0;
    for (const {section, tables, notes, text} of groups) {
      let total = 0;
      for (const {table, rows} of tables) {
        let shown = 0;
        for (const {row, name} of rows) {
          row.hidden = !matches(name);
          if (!row.hidden) shown++;
        }
        table.hidden = !shown;
        const sub = table.closest(".param-subsection");
        if (sub) sub.hidden = table.hidden;
        total += shown;
      }
      for (const note of notes) {
        note.hidden = !total && !matches(normalize(section.dataset.scope + " " + note.textContent));
      }
      section.hidden = !total && !matches(text);
      if (!section.hidden) sections++;
      count += total;
    }
    for (const part of parts) {
      part.hidden = !part.querySelector(".param-group:not([hidden])");
    }
    for (const link of links) {
      link.hidden = document.getElementById(link.hash.slice(1)).hidden;
    }
    for (const row of all(document, ".param-index dl > div, .param-directory-row")) {
      row.hidden = !row.querySelector("a:not([hidden])");
    }
    document.querySelector(".param-note").hidden = !!terms.length;
    status.textContent = terms.length ? (sections
      ? "匹配 " + count + " 条参数，涉及 " + sections + " 节"
      : "没有匹配项，请更换关键词") : "";
  }

  function clear() {
    input.value = "";
    filter();
  }
  form.hidden = false;
  form.addEventListener("submit", event => event.preventDefault());
  form.addEventListener("reset", event => { event.preventDefault(); clear(); input.focus(); });
  input.addEventListener("input", filter);
  input.addEventListener("keydown", event => {
    if (event.key === "Escape") clear();
  });
  // A cross-reference or browser history may point outside the current filter.
  function revealTarget() {
    let id;
    try { id = decodeURIComponent(location.hash.slice(1)); } catch { return; }
    const target = document.getElementById(id);
    if (target?.closest("[hidden]")) {
      clear();
      target.scrollIntoView();
    }
  }
  window.addEventListener("hashchange", revealTarget);
  window.addEventListener("pageshow", () => { filter(); revealTarget(); });
})();
