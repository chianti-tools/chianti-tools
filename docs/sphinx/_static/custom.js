/* Sidebar defaults for the Sphinx RTD theme.
 *
 * On the landing page, keep the user guide expanded and keep the API reference
 * and validation report collapsed.  On other pages, do not collapse the current
 * top-level section; otherwise the active page can lose its children in the
 * sidebar and the section becomes impossible to browse/expand.
 */
(function () {
  function linkText(anchor) {
    return (anchor.textContent || "").replace(/\s+/g, " ").trim().toLowerCase();
  }

  function findTopLevelItem(labelPart, hrefPart) {
    var anchors = document.querySelectorAll(".wy-menu-vertical li.toctree-l1 > a.reference.internal");
    for (var i = 0; i < anchors.length; i += 1) {
      var a = anchors[i];
      var text = linkText(a);
      var href = a.getAttribute("href") || "";
      if ((labelPart && text.indexOf(labelPart) !== -1) || (hrefPart && href.indexOf(hrefPart) !== -1)) {
        return a.parentElement;
      }
    }
    return null;
  }

  function isCurrentItem(li) {
    return !!(li && li.classList.contains("current"));
  }

  function expandItem(li) {
    if (!li) return;
    li.classList.add("current");
    li.classList.remove("collapsed");
    var nested = li.querySelectorAll(":scope > ul");
    for (var i = 0; i < nested.length; i += 1) {
      nested[i].style.display = "block";
    }
  }

  function collapseItem(li) {
    if (!li || isCurrentItem(li)) return;
    li.classList.remove("current");
    li.classList.add("collapsed");
    var nested = li.querySelectorAll(":scope > ul");
    for (var i = 0; i < nested.length; i += 1) {
      nested[i].style.display = "none";
    }
  }

  function isIndexPage() {
    var path = window.location.pathname || "";
    return path === "" || path.endsWith("/") || path.endsWith("index.html");
  }

  function applySidebarDefaults() {
    var userGuide = findTopLevelItem("chianti-tools user guide", "user_guide");
    var apiReference = findTopLevelItem("chianti-tool api reference", "api_reference");
    var validationReport = findTopLevelItem("chianti-tools validation report", "validation_report");

    expandItem(userGuide);

    if (isIndexPage()) {
      collapseItem(apiReference);
      collapseItem(validationReport);
    } else {
      if (isCurrentItem(apiReference)) expandItem(apiReference);
      if (isCurrentItem(validationReport)) expandItem(validationReport);
    }
  }

  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", applySidebarDefaults);
  } else {
    applySidebarDefaults();
  }
})();
