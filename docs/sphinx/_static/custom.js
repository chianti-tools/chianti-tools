/* Keep the user guide expanded on the Sphinx landing page, while leaving
 * the API reference and validation report top-level entries collapsed. */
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
    if (!li) return;
    li.classList.remove("current");
    li.classList.add("collapsed");
    var nested = li.querySelectorAll(":scope > ul");
    for (var i = 0; i < nested.length; i += 1) {
      nested[i].style.display = "none";
    }
  }

  function applySidebarDefaults() {
    expandItem(findTopLevelItem("chianti-tools user guide", "user_guide"));
    collapseItem(findTopLevelItem("chianti-tool api reference", "api_reference"));
    collapseItem(findTopLevelItem("chianti-tool validation report", "validation_report"));
  }

  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", applySidebarDefaults);
  } else {
    applySidebarDefaults();
  }
})();
