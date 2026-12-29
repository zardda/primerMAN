(function () {
  "use strict";

  var REPO_BLOB_BASE = "https://github.com/zardda/primerMAN/blob/main/";

  var DOCS_MANIFEST = [
    { file: "README.md", title: "Documentation Hub", group: "Overview" },
    { file: "MENU_BAR.md", title: "Menu Bar Reference", group: "Top Menu Bar" },
    { file: "PRIMER_AND_SEQUENCE.md", title: "Sequence & Primer Design", group: "Workspaces" },
    { file: "KO_AND_MUTATION.md", title: "Knockout & Point Mutation", group: "Workspaces" },
    { file: "GENOME_AND_ANALYSIS.md", title: "Genome Browser & Analysis", group: "Workspaces" },
    { file: "PLASMID_CLONING_WHITEBOARD.md", title: "Plasmid, Cloning & Whiteboard", group: "Workspaces" },
    { file: "AI_CLI_GUIDE.md", title: "AI-Agent CLI & MCP (45 Tools)", group: "Automation" },
    { file: "THERMODYNAMICS_AND_DATA.md", title: "Thermodynamics & Data", group: "Reference" }
  ];

  var docCache = Object.create(null);
  var currentFile = null;
  var preloadStarted = false;

  var viewOverview = document.getElementById("view-overview");
  var viewDoc = document.getElementById("view-doc");
  var sidebarNav = document.getElementById("sidebar-nav");
  var docContent = document.getElementById("doc-content");
  var docToc = document.getElementById("doc-toc");
  var docBreadcrumb = document.getElementById("doc-breadcrumb");
  var docGithubLink = document.getElementById("doc-github-link");
  var docPager = document.getElementById("doc-pager");
  var searchInput = document.getElementById("doc-search");
  var searchClear = document.getElementById("doc-search-clear");
  var searchResults = document.getElementById("search-results");
  var themeToggle = document.getElementById("theme-toggle");
  var themeIcon = document.getElementById("theme-icon");
  var mobileMenuBtn = document.getElementById("mobile-menu-btn");
  var topnav = document.getElementById("topnav");
  var sidebar = document.getElementById("docs-sidebar");
  var sidebarToggle = document.getElementById("sidebar-toggle");
  var sidebarBackdrop = document.getElementById("sidebar-backdrop");

  function escapeHtml(str) {
    return String(str)
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;")
      .replace(/"/g, "&quot;");
  }

  function slugify(text) {
    return text
      .replace(/<[^>]+>/g, "")
      .replace(/`([^`]*)`/g, "$1")
      .trim()
      .toLowerCase()
      .replace(/[^\w\s-]/g, "")
      .replace(/\s+/g, "-");
  }

  function humanizeMath(expr) {
    return expr
      .replace(/\\text\{([^}]*)\}/g, "$1")
      .replace(/\\mathrm\{([^}]*)\}/g, "$1")
      .replace(/\\sqrt\{([^}]*)\}/g, "&radic;($1)")
      .replace(/\\cdot/g, "&middot;")
      .replace(/\\times/g, "&times;")
      .replace(/\\Delta/g, "&Delta;")
      .replace(/\\min/g, "min")
      .replace(/\\ge/g, "&ge;")
      .replace(/\\le/g, "&le;")
      .replace(/\\\|/g, "|")
      .replace(/\^\{([^}]*)\}/g, "<sup>$1</sup>")
      .replace(/_\{([^}]*)\}/g, "<sub>$1</sub>")
      .replace(/_([a-zA-Z0-9])/g, "<sub>$1</sub>")
      .replace(/\\([a-zA-Z]+)/g, "$1")
      .trim();
  }

  function rewriteHref(rawHref, baseFile) {
    var href = rawHref.trim();
    if (/^(https?:\/\/|mailto:)/i.test(href)) {
      return { url: href, external: true };
    }
    if (href.charAt(0) === "#") {
      return { url: "#doc/" + baseFile + href, external: false };
    }
    if (href.indexOf("../") === 0) {
      return { url: REPO_BLOB_BASE + href.replace(/^\.\.\//, ""), external: true };
    }
    if (/\.md($|#)/i.test(href)) {
      var parts = href.split("#");
      var file = parts[0].replace(/^\.\//, "");
      var anchor = parts[1] ? "#" + parts[1] : "";
      return { url: "#doc/" + file + anchor, external: false };
    }
    return { url: REPO_BLOB_BASE + "docs/" + href.replace(/^\.\//, ""), external: true };
  }

  function renderInline(raw, baseFile) {
    var placeholders = [];
    function stash(html) {
      var token = "\u0000" + placeholders.length + "\u0000";
      placeholders.push(html);
      return token;
    }

    var text = String(raw);

    // Inline code
    text = text.replace(/`([^`]+)`/g, function (_, code) {
      return stash("<code>" + escapeHtml(code) + "</code>");
    });

    // Inline math $...$
    text = text.replace(/\$([^$\n]+)\$/g, function (_, expr) {
      return stash('<span class="math-inline">' + humanizeMath(escapeHtml(expr)) + "</span>");
    });

    // Autolinks <http://...>
    text = text.replace(/<(https?:\/\/[^>]+)>/g, function (_, url) {
      var safe = escapeHtml(url);
      return stash('<a href="' + safe + '" target="_blank" rel="noopener noreferrer">' + safe + "</a>");
    });

    // Markdown links [label](href)
    text = text.replace(/\[([^\]]+)\]\(([^)]+)\)/g, function (_, label, href) {
      var mapped = rewriteHref(href, baseFile);
      var extAttr = mapped.external ? ' target="_blank" rel="noopener noreferrer"' : "";
      return stash(
        '<a href="' +
          escapeHtml(mapped.url) +
          '"' +
          extAttr +
          ">" +
          renderInline(label, baseFile) +
          "</a>"
      );
    });

    text = escapeHtml(text);
    text = text.replace(/\*\*([^*]+)\*\*/g, "<strong>$1</strong>");
    text = text.replace(/\*([^*\n]+)\*/g, "<em>$1</em>");
    text = text.replace(/~~([^~]+)~~/g, "<del>$1</del>");

    text = text.replace(/\u0000(\d+)\u0000/g, function (_, idx) {
      return placeholders[Number(idx)];
    });
    return text;
  }

  function splitTableRow(line) {
    var s = line.trim();
    if (s.charAt(0) === "|") s = s.slice(1);
    if (s.charAt(s.length - 1) === "|") s = s.slice(0, -1);
    var cells = [];
    var cur = "";
    for (var i = 0; i < s.length; i++) {
      if (s.charAt(i) === "\\" && i + 1 < s.length && s.charAt(i + 1) === "|") {
        cur += "|";
        i++;
      } else if (s.charAt(i) === "|") {
        cells.push(cur.trim());
        cur = "";
      } else {
        cur += s.charAt(i);
      }
    }
    cells.push(cur.trim());
    return cells;
  }

  function isTableSep(line) {
    return /^\|?\s*:?-{3,}:?\s*(\|\s*:?-{3,}:?\s*)+\|?$/.test(line.trim());
  }

  function renderListBlock(lines, startIdx, baseFile) {
    var items = [];
    var i = startIdx;
    var firstMatch = lines[i].match(/^(\s*)([-*+]|\d+\.)\s+(.*)$/);
    var baseIndent = firstMatch[1].length;
    var ordered = /\d+\./.test(firstMatch[2]);

    while (i < lines.length) {
      var line = lines[i];
      if (!line.trim()) {
        break;
      }
      var m = line.match(/^(\s*)([-*+]|\d+\.)\s+(.*)$/);
      if (!m) {
        if (line.match(/^\s{2,}\S/) && items.length > 0) {
          items[items.length - 1].extra.push(line.trim());
          i++;
          continue;
        }
        break;
      }
      var indent = m[1].length;
      if (indent < baseIndent) {
        break;
      }
      if (indent > baseIndent && items.length > 0) {
        var nested = renderListBlock(lines, i, baseFile);
        items[items.length - 1].children.push(nested.html);
        i = nested.nextIdx;
        continue;
      }
      items.push({ text: m[3], extra: [], children: [] });
      i++;
    }

    var tag = ordered ? "ol" : "ul";
    var out = ["<" + tag + ">"];
    for (var j = 0; j < items.length; j++) {
      var it = items[j];
      var html = renderInline(it.text, baseFile);
      if (it.extra.length > 0) {
        html += " " + renderInline(it.extra.join(" "), baseFile);
      }
      if (it.children.length > 0) {
        html += it.children.join("");
      }
      out.push("<li>" + html + "</li>");
    }
    out.push("</" + tag + ">");
    return { html: out.join("\n"), nextIdx: i };
  }

  function renderMarkdown(md, baseFile) {
    var lines = md.replace(/\r\n/g, "\n").split("\n");
    var html = [];
    var toc = [];
    var usedSlugs = Object.create(null);
    var i = 0;

    function uniqueSlug(rawText) {
      var s = slugify(rawText) || "section";
      if (!usedSlugs[s]) {
        usedSlugs[s] = 1;
        return s;
      }
      var n = usedSlugs[s]++;
      return s + "-" + n;
    }

    while (i < lines.length) {
      var line = lines[i];

      if (!line.trim()) {
        i++;
        continue;
      }

      // Fenced code block
      var fence = line.match(/^```([\w-]*)\s*$/);
      if (fence) {
        var lang = fence[1] || "";
        var codeLines = [];
        i++;
        while (i < lines.length && !/^```\s*$/.test(lines[i])) {
          codeLines.push(lines[i]);
          i++;
        }
        if (i < lines.length) i++;
        var codeEsc = escapeHtml(codeLines.join("\n"));
        html.push(
          '<div class="code-block">' +
            '<button type="button" class="copy-btn">Copy</button>' +
            '<pre><code class="lang-' +
            escapeHtml(lang) +
            '">' +
            codeEsc +
            "</code></pre></div>"
        );
        continue;
      }

      // Display math $$...$$
      var trimmed = line.trim();
      if (trimmed.indexOf("$$") === 0 && trimmed.lastIndexOf("$$") === trimmed.length - 2 && trimmed.length > 4) {
        var expr = trimmed.slice(2, -2);
        html.push('<div class="math-display">' + humanizeMath(escapeHtml(expr)) + "</div>");
        i++;
        continue;
      }

      // Horizontal rule
      if (/^---+\s*$/.test(trimmed)) {
        html.push("<hr />");
        i++;
        continue;
      }

      // Heading
      var hm = line.match(/^(#{1,4})\s+(.+)$/);
      if (hm) {
        var level = hm[1].length;
        var rawHeading = hm[2].trim();
        var id = uniqueSlug(rawHeading);
        if (level === 2 || level === 3) {
          toc.push({ level: level, id: id, text: rawHeading.replace(/`([^`]*)`/g, "$1").replace(/\[([^\]]+)\]\([^)]+\)/g, "$1") });
        }
        var anchor = level >= 2
          ? ' <a class="heading-anchor" href="#doc/' + escapeHtml(baseFile) + "#" + escapeHtml(id) + '" aria-label="Link to section">#</a>'
          : "";
        html.push("<h" + level + ' id="' + escapeHtml(id) + '">' + renderInline(rawHeading, baseFile) + anchor + "</h" + level + ">");
        i++;
        continue;
      }

      // GFM Table
      if (line.indexOf("|") !== -1 && i + 1 < lines.length && isTableSep(lines[i + 1])) {
        var headers = splitTableRow(line);
        i += 2;
        var rows = [];
        while (i < lines.length && lines[i].trim() && lines[i].indexOf("|") !== -1) {
          rows.push(splitTableRow(lines[i]));
          i++;
        }
        var tbl = ['<div class="table-wrap"><table><thead><tr>'];
        for (var h = 0; h < headers.length; h++) {
          tbl.push("<th>" + renderInline(headers[h], baseFile) + "</th>");
        }
        tbl.push("</tr></thead><tbody>");
        for (var r = 0; r < rows.length; r++) {
          tbl.push("<tr>");
          for (var c = 0; c < headers.length; c++) {
            tbl.push("<td>" + renderInline(rows[r][c] || "", baseFile) + "</td>");
          }
          tbl.push("</tr>");
        }
        tbl.push("</tbody></table></div>");
        html.push(tbl.join(""));
        continue;
      }

      // Blockquote
      if (/^>\s?/.test(line)) {
        var qLines = [];
        while (i < lines.length && /^>\s?/.test(lines[i])) {
          qLines.push(lines[i].replace(/^>\s?/, ""));
          i++;
        }
        html.push("<blockquote><p>" + renderInline(qLines.join(" "), baseFile) + "</p></blockquote>");
        continue;
      }

      // List
      if (/^\s*([-*+]|\d+\.)\s+/.test(line)) {
        var listRes = renderListBlock(lines, i, baseFile);
        html.push(listRes.html);
        i = listRes.nextIdx;
        continue;
      }

      // Paragraph
      var pLines = [];
      while (
        i < lines.length &&
        lines[i].trim() &&
        !/^```/.test(lines[i]) &&
        !/^#{1,4}\s+/.test(lines[i]) &&
        !/^---+\s*$/.test(lines[i].trim()) &&
        !/^>\s?/.test(lines[i]) &&
        !/^\s*([-*+]|\d+\.)\s+/.test(lines[i]) &&
        !(lines[i].indexOf("|") !== -1 && i + 1 < lines.length && isTableSep(lines[i + 1]))
      ) {
        pLines.push(lines[i].trim());
        i++;
      }
      html.push("<p>" + renderInline(pLines.join(" "), baseFile) + "</p>");
    }

    return { html: html.join("\n"), toc: toc };
  }

  function buildSidebar() {
    var groups = [];
    var groupMap = Object.create(null);
    for (var i = 0; i < DOCS_MANIFEST.length; i++) {
      var entry = DOCS_MANIFEST[i];
      if (!groupMap[entry.group]) {
        groupMap[entry.group] = [];
        groups.push(entry.group);
      }
      groupMap[entry.group].push(entry);
    }

    var out = [];
    for (var g = 0; g < groups.length; g++) {
      var gName = groups[g];
      out.push('<div class="nav-group">');
      out.push('<div class="nav-group-title">' + escapeHtml(gName) + "</div>");
      var list = groupMap[gName];
      for (var k = 0; k < list.length; k++) {
        out.push(
          '<a class="nav-link" href="#doc/' +
            escapeHtml(list[k].file) +
            '" data-doc-file="' +
            escapeHtml(list[k].file) +
            '">' +
            escapeHtml(list[k].title) +
            "</a>"
        );
      }
      out.push("</div>");
    }
    sidebarNav.innerHTML = out.join("");
  }

  function setActiveTopNav(key) {
    var links = topnav.querySelectorAll("a[data-nav]");
    for (var i = 0; i < links.length; i++) {
      links[i].classList.toggle("active", links[i].getAttribute("data-nav") === key);
    }
  }

  function fetchDoc(file) {
    if (docCache[file]) {
      return Promise.resolve(docCache[file]);
    }
    return fetch(file)
      .then(function (resp) {
        if (!resp.ok) throw new Error("HTTP " + resp.status);
        return resp.text();
      })
      .then(function (text) {
        docCache[file] = text;
        return text;
      });
  }

  function preloadAllDocs() {
    if (preloadStarted) return;
    preloadStarted = true;
    DOCS_MANIFEST.forEach(function (entry) {
      fetchDoc(entry.file).catch(function () {});
    });
  }

  function updatePager(file) {
    var idx = -1;
    for (var i = 0; i < DOCS_MANIFEST.length; i++) {
      if (DOCS_MANIFEST[i].file === file) {
        idx = i;
        break;
      }
    }
    var parts = [];
    if (idx > 0) {
      var prev = DOCS_MANIFEST[idx - 1];
      parts.push(
        '<a class="pager-link prev" href="#doc/' +
          escapeHtml(prev.file) +
          '"><div class="pager-label">&larr; Previous</div>' +
          '<div class="pager-title">' +
          escapeHtml(prev.title) +
          "</div></a>"
      );
    }
    if (idx >= 0 && idx < DOCS_MANIFEST.length - 1) {
      var next = DOCS_MANIFEST[idx + 1];
      parts.push(
        '<a class="pager-link next" href="#doc/' +
          escapeHtml(next.file) +
          '"><div class="pager-label">Next &rarr;</div>' +
          '<div class="pager-title">' +
          escapeHtml(next.title) +
          "</div></a>"
      );
    }
    docPager.innerHTML = parts.join("");
  }

  function attachCopyButtons() {
    var btns = docContent.querySelectorAll(".copy-btn");
    for (var i = 0; i < btns.length; i++) {
      btns[i].addEventListener("click", function () {
        var btn = this;
        var code = btn.parentElement.querySelector("code");
        if (!code || !navigator.clipboard) return;
        navigator.clipboard.writeText(code.textContent).then(function () {
          btn.textContent = "Copied";
          setTimeout(function () {
            btn.textContent = "Copy";
          }, 1200);
        });
      });
    }
  }

  function showOverview() {
    viewOverview.classList.remove("hidden");
    viewDoc.classList.add("hidden");
    setActiveTopNav("overview");
    document.title = "primerMAN — Documentation";
    closeMobileDrawers();
    window.scrollTo({ top: 0, behavior: "auto" });
  }

  function showDocument(file, anchor) {
    var known = DOCS_MANIFEST.find(function (d) {
      return d.file.toLowerCase() === file.toLowerCase();
    });
    var targetFile = known ? known.file : "README.md";

    viewOverview.classList.add("hidden");
    viewDoc.classList.remove("hidden");

    if (targetFile === "MENU_BAR.md") {
      setActiveTopNav("menubar");
    } else if (targetFile === "AI_CLI_GUIDE.md") {
      setActiveTopNav("cli");
    } else {
      setActiveTopNav("document");
    }

    var sideLinks = sidebarNav.querySelectorAll("a[data-doc-file]");
    for (var i = 0; i < sideLinks.length; i++) {
      sideLinks[i].classList.toggle("active", sideLinks[i].getAttribute("data-doc-file") === targetFile);
    }

    var entry = known || DOCS_MANIFEST[0];
    docBreadcrumb.textContent = "Document / " + entry.group + " / " + entry.title;
    docGithubLink.href = REPO_BLOB_BASE + "docs/" + targetFile;
    document.title = entry.title + " — primerMAN Docs";
    updatePager(targetFile);
    closeMobileDrawers();
    preloadAllDocs();

    function applyAnchor() {
      if (anchor) {
        var el = document.getElementById(anchor);
        if (el) {
          el.scrollIntoView({ behavior: "auto" });
          return;
        }
      }
      window.scrollTo({ top: 0, behavior: "auto" });
    }

    if (currentFile === targetFile && docCache[targetFile]) {
      applyAnchor();
      return;
    }

    docContent.innerHTML = '<p class="loading-text">Loading ' + escapeHtml(targetFile) + "...</p>";
    docToc.innerHTML = "";

    fetchDoc(targetFile)
      .then(function (md) {
        currentFile = targetFile;
        var rendered = renderMarkdown(md, targetFile);
        docContent.innerHTML = rendered.html;
        attachCopyButtons();

        var tocHtml = [];
        for (var t = 0; t < rendered.toc.length; t++) {
          var item = rendered.toc[t];
          tocHtml.push(
            '<a class="toc-h' +
              item.level +
              '" href="#doc/' +
              escapeHtml(targetFile) +
              "#" +
              escapeHtml(item.id) +
              '">' +
              escapeHtml(item.text) +
              "</a>"
          );
        }
        docToc.innerHTML = tocHtml.join("");
        applyAnchor();
      })
      .catch(function (err) {
        docContent.innerHTML =
          "<p>Failed to load <code>" +
          escapeHtml(targetFile) +
          "</code> (" +
          escapeHtml(err.message) +
          ").</p>";
      });
  }

  function routeFromHash() {
    var hash = window.location.hash || "#overview";
    if (hash === "#" || hash === "#overview") {
      showOverview();
      return;
    }
    if (hash.indexOf("#doc/") === 0) {
      var rest = hash.slice(5);
      var hashPos = rest.indexOf("#");
      var file = hashPos === -1 ? rest : rest.slice(0, hashPos);
      var anchor = hashPos === -1 ? "" : rest.slice(hashPos + 1);
      showDocument(file || "README.md", anchor);
      return;
    }
    showOverview();
  }

  function runSearch(query) {
    var q = query.trim();
    searchClear.classList.toggle("hidden", !q);
    if (!q) {
      searchResults.classList.add("hidden");
      searchResults.innerHTML = "";
      return;
    }
    preloadAllDocs();
    var qLower = q.toLowerCase();
    var hits = [];

    for (var i = 0; i < DOCS_MANIFEST.length; i++) {
      var entry = DOCS_MANIFEST[i];
      var text = docCache[entry.file];
      if (!text) continue;
      var lines = text.replace(/\r\n/g, "\n").split("\n");
      var lastHeading = entry.title;
      var countForDoc = 0;
      for (var l = 0; l < lines.length; l++) {
        var ln = lines[l];
        var hm = ln.match(/^#{1,3}\s+(.+)$/);
        if (hm) {
          lastHeading = hm[1].replace(/`([^`]*)`/g, "$1").trim();
        }
        var pos = ln.toLowerCase().indexOf(qLower);
        if (pos !== -1 && countForDoc < 3) {
          var start = Math.max(0, pos - 30);
          var end = Math.min(ln.length, pos + q.length + 50);
          var rawSnippet = ln.slice(start, end).trim();
          var escSnippet = escapeHtml(rawSnippet);
          var escQ = escapeHtml(q).replace(/[.*+?^${}()|[\]\\]/g, "\\$&");
          var hiSnippet = escSnippet.replace(new RegExp(escQ, "ig"), "<mark>$&</mark>");
          hits.push({
            file: entry.file,
            title: entry.title,
            anchor: hm ? slugify(hm[1]) : slugify(lastHeading),
            snippet: (start > 0 ? "..." : "") + hiSnippet + (end < ln.length ? "..." : "")
          });
          countForDoc++;
        }
      }
    }

    searchResults.classList.remove("hidden");
    if (hits.length === 0) {
      searchResults.innerHTML = '<div class="search-hit"><div class="search-hit-snippet">No matches found.</div></div>';
      return;
    }
    searchResults.innerHTML = hits
      .slice(0, 18)
      .map(function (h) {
        var href = "#doc/" + h.file + (h.anchor ? "#" + h.anchor : "");
        return (
          '<a class="search-hit" href="' +
          escapeHtml(href) +
          '"><div class="search-hit-title">' +
          escapeHtml(h.title) +
          '</div><div class="search-hit-snippet">' +
          h.snippet +
          "</div></a>"
        );
      })
      .join("");
  }

  function applyTheme(theme) {
    document.documentElement.setAttribute("data-theme", theme);
    themeIcon.innerHTML = theme === "dark" ? "&#9728;" : "&#9790;";
    try {
      localStorage.setItem("primerman-docs-theme", theme);
    } catch (e) {}
  }

  function closeMobileDrawers() {
    topnav.classList.remove("open");
    mobileMenuBtn.setAttribute("aria-expanded", "false");
    sidebar.classList.remove("open");
    sidebarBackdrop.classList.add("hidden");
  }

  // Init theme
  var savedTheme = "light";
  try {
    savedTheme =
      localStorage.getItem("primerman-docs-theme") ||
      (window.matchMedia && window.matchMedia("(prefers-color-scheme: dark)").matches ? "dark" : "light");
  } catch (e) {}
  applyTheme(savedTheme);

  themeToggle.addEventListener("click", function () {
    var cur = document.documentElement.getAttribute("data-theme");
    applyTheme(cur === "dark" ? "light" : "dark");
  });

  mobileMenuBtn.addEventListener("click", function () {
    var open = topnav.classList.toggle("open");
    mobileMenuBtn.setAttribute("aria-expanded", String(open));
  });

  sidebarToggle.addEventListener("click", function () {
    sidebar.classList.add("open");
    sidebarBackdrop.classList.remove("hidden");
  });

  sidebarBackdrop.addEventListener("click", closeMobileDrawers);

  searchInput.addEventListener("input", function () {
    runSearch(searchInput.value);
  });

  searchClear.addEventListener("click", function () {
    searchInput.value = "";
    runSearch("");
    searchInput.focus();
  });

  buildSidebar();
  window.addEventListener("hashchange", routeFromHash);
  routeFromHash();
})();
