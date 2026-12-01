(() => {
  const chapters = [...document.querySelectorAll("[data-legacy-chapter]")];
  function routeBookmark() {
    const id = location.hash.slice(1);
    const chapter = chapters.find(chapter => chapter.id === id || chapter.id + "-title" === id);
    const href = id === "changes" ? "changes.html" : chapter?.querySelector("a").href;
    if (!href) return;
    const next = new URL(href, location.href);
    next.search = location.search;
    if (chapter) next.hash = id;
    location.replace(next);
  }
  window.addEventListener("hashchange", routeBookmark);
  routeBookmark();
})();
