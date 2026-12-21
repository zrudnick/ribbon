// Site navigation: the one place to add, rename, or reorder pages.
// Each page has <nav id="sidebar"></nav> and <div id="pager"></div>; this file
// fills them in, with every section open, and adds the last-modified date to the footer.
const NAV = [
  {
    section: "Getting started",
    pages: [
      ["index.html", "Introduction"],
      ["installation.html", "Installation"],
      ["quick-start.html", "Quick start"],
    ],
  },
  {
    section: "Command-line interface",
    pages: [
      ["cli-input.html", "Input"],
      ["cli-library.html", "Library"],
      ["cli-output.html", "Output options"],
      ["cli-assembly.html", "Assembly thresholds"],
      ["cli-precision.html", "Sensitivity options"],
      ["cli-run.html", "Threads and logging"],
    ],
  },
  {
    section: "Output",
    pages: [
      ["output-gtf.html", "Assembled GTF"],
      ["output-cells.html", "Per-cell GTFs"],
      ["output-quant.html", "Quantification tables"],
    ],
  },
];

(function () {
  const here = location.pathname.split("/").pop() || "index.html";
  const flat = NAV.flatMap((s) => s.pages);

  const sidebar = document.getElementById("sidebar");
  if (sidebar) {
    for (const s of NAV) {
      const details = document.createElement("details");
      details.open = true;
      const summary = document.createElement("summary");
      summary.textContent = s.section;
      details.appendChild(summary);
      const ul = document.createElement("ul");
      for (const [href, title] of s.pages) {
        const li = document.createElement("li");
        const a = document.createElement("a");
        a.href = href;
        a.textContent = title;
        if (href === here) a.className = "active";
        li.appendChild(a);
        ul.appendChild(li);
      }
      details.appendChild(ul);
      sidebar.appendChild(details);
    }
  }

  // previous / next links, in sidebar order
  const pager = document.getElementById("pager");
  const i = flat.findIndex(([href]) => href === here);
  if (pager && i >= 0) {
    if (i > 0) {
      const a = document.createElement("a");
      a.href = flat[i - 1][0];
      a.className = "prev";
      a.textContent = "← " + flat[i - 1][1];
      pager.appendChild(a);
    }
    if (i < flat.length - 1) {
      const a = document.createElement("a");
      a.href = flat[i + 1][0];
      a.className = "next";
      a.textContent = flat[i + 1][1] + " →";
      pager.appendChild(a);
    }
  }

  // the page's last change, from the server's Last-Modified date
  const footer = document.querySelector("footer");
  const changed = new Date(document.lastModified);
  if (footer && !isNaN(changed)) {
    const span = document.createElement("span");
    span.className = "modified";
    span.textContent = "Last modified: " + changed.toISOString().slice(0, 10);
    footer.prepend(span);
  }

  // small screens: the menu button shows and hides the sidebar
  const button = document.getElementById("menu-button");
  if (button && sidebar) {
    button.addEventListener("click", () => {
      const open = sidebar.classList.toggle("open");
      button.setAttribute("aria-expanded", open);
    });
  }
})();
