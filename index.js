// AutoPipe Plugin: gff-viewer
// Interactive GFF/GTF annotation viewer

(function() {
  // ── Inlined BGZF reader (bundled so no extra file fetch is needed) ──
// Shared BGZF streaming reader for AutoPipe text-format viewers.
//
// A .vcf.gz / .bed.gz / .gff.gz file is BGZF: a run of standalone gzip members.
// The /file/ endpoint only returns bytes for ranged requests, so the file is
// pulled in 1 MB chunks, each member inflated on its own (no reliance on
// multi-member DecompressionStream), and handed to the caller line by line.
// One page needs only the leading chunks, so large files never fully download.
//
// Exposes window.AutoPipeBgzf = { lineReader(fileUrl) -> { readLines(n) } }.
// A plain (non-bgzipped) .gz still decodes: DecompressionStream handles the
// single member, and the walk simply stops after it.

(function () {
  if (window.AutoPipeBgzf) return;

  var CHUNK = 1 << 20;

  function rangeFetch(url, start, end) {
    return fetch(url, { headers: { Range: 'bytes=' + start + '-' + end } })
      .then(function (r) {
        if (!r.ok) throw new Error('range request failed: ' + r.status);
        return r.arrayBuffer();
      });
  }

  function inflateMember(bytes) {
    var stream = new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'));
    return new Response(stream).arrayBuffer();
  }

  // Inflate the leading gzip members of `buffer`. Returns the decompressed
  // bytes plus how many compressed bytes were consumed, so the caller knows
  // where the next fetch begins.
  function bgzfInflate(buffer) {
    var view = new DataView(buffer);
    var parts = [];
    var off = 0;

    function step() {
      if (off + 18 > buffer.byteLength) return Promise.resolve(parts);
      if (view.getUint8(off) !== 0x1f || view.getUint8(off + 1) !== 0x8b) {
        return Promise.resolve(parts);
      }
      // BGZF members carry a BC extra subfield with the member length - 1.
      // A plain gzip member has no BC field; fall back to consuming the whole
      // remaining buffer as one member in that case.
      var xlen = view.getUint16(off + 10, true);
      var bsize = -1;
      var p = off + 12;
      var xend = p + xlen;
      while (p + 4 <= xend) {
        var slen = view.getUint16(p + 2, true);
        if (view.getUint8(p) === 66 && view.getUint8(p + 1) === 67) {
          bsize = view.getUint16(p + 4, true) + 1;
          break;
        }
        p += 4 + slen;
      }
      if (bsize <= 0) {
        // Plain gzip (no BC field): inflate the rest as a single member.
        var whole = new Uint8Array(buffer, off);
        return inflateMember(whole).then(function (out) {
          parts.push(new Uint8Array(out));
          off = buffer.byteLength;
          return parts;
        });
      }
      if (off + bsize > buffer.byteLength) return Promise.resolve(parts);
      var member = new Uint8Array(buffer, off, bsize);
      off += bsize;
      return inflateMember(member).then(function (out) {
        parts.push(new Uint8Array(out));
        return step();
      });
    }

    return step().then(function (list) {
      var total = 0;
      list.forEach(function (a) { total += a.length; });
      var merged = new Uint8Array(total);
      var at = 0;
      list.forEach(function (a) { merged.set(a, at); at += a.length; });
      return { data: merged, consumed: off };
    });
  }

  // Sequential reader over the decompressed byte stream. `text` accumulates
  // the inflated tail that has not yet been split into complete lines.
  function lineReader(fileUrl) {
    var st = { coffset: 0, tail: '', eof: false, decoder: new TextDecoder() };

    function refill() {
      if (st.eof) return Promise.resolve(false);
      return rangeFetch(fileUrl, st.coffset, st.coffset + CHUNK - 1)
        .then(function (ab) {
          if (ab.byteLength === 0) { st.eof = true; return false; }
          return bgzfInflate(ab).then(function (res) {
            if (!res.consumed) { st.eof = true; return false; }
            st.coffset += res.consumed;
            if (ab.byteLength < CHUNK) st.eof = true;
            st.tail += st.decoder.decode(res.data, { stream: true });
            return true;
          });
        })
        .catch(function () { st.eof = true; return false; });
    }

    // Read up to `n` complete lines. Fewer means end of file.
    function readLines(n) {
      var out = [];

      function pull() {
        var nl;
        while (out.length < n && (nl = st.tail.indexOf('\n')) >= 0) {
          out.push(st.tail.slice(0, nl));
          st.tail = st.tail.slice(nl + 1);
        }
        if (out.length >= n) return Promise.resolve(out);
        if (st.eof) {
          if (st.tail.length) { out.push(st.tail); st.tail = ''; }
          return Promise.resolve(out);
        }
        return refill().then(pull);
      }
      return pull();
    }

    return { readLines: readLines, state: st };
  }

  window.AutoPipeBgzf = {
    available: typeof DecompressionStream !== 'undefined',
    lineReader: lineReader
  };
})();


  var GFF_HEADERS = ['seqid','source','type','start','end','score','strand','phase','attributes'];
  var PAGE_SIZE = 100;

  var FEATURE_COLORS = {
    gene: 'feature-gene', mrna: 'feature-mrna', transcript: 'feature-mrna',
    exon: 'feature-exon', cds: 'feature-cds',
    five_prime_utr: 'feature-utr', three_prime_utr: 'feature-utr',
    utr: 'feature-utr'
  };

  var allRecords = [];
  var filteredRecords = [];
  var sortCol = -1;
  var sortAsc = true;
  var currentPage = 0;
  var filterText = '';
  var filterChrom = '';
  var filterType = '';
  var rootEl = null;

  function parse(text) {
    var lines = text.split('\n');
    var recs = [];
    for (var i = 0; i < lines.length; i++) {
      var l = lines[i].trim();
      if (!l || l[0] === '#') continue;
      var cols = l.split('\t');
      if (cols.length >= 9) recs.push(cols.slice(0, 9));
    }
    return recs;
  }

  function getUniqueCol(recs, col) {
    var seen = {};
    var list = [];
    for (var i = 0; i < recs.length; i++) {
      var v = recs[i][col];
      if (v && !seen[v]) { seen[v] = true; list.push(v); }
    }
    return list;
  }

  function regionLen(rec) {
    var s = parseInt(rec[3], 10);
    var e = parseInt(rec[4], 10);
    return isNaN(s) || isNaN(e) ? 0 : e - s + 1;
  }

  function formatNum(n) { return n.toLocaleString(); }

  function parseAttrs(str) {
    if (!str || str === '.') return [];
    var pairs = [];
    // GFF3: key=value; GTF: key "value";
    var parts = str.split(';');
    for (var i = 0; i < parts.length; i++) {
      var p = parts[i].trim();
      if (!p) continue;
      var eq = p.indexOf('=');
      var sp = p.indexOf(' ');
      if (eq > 0) {
        pairs.push({ key: p.substring(0, eq), val: p.substring(eq + 1) });
      } else if (sp > 0) {
        var k = p.substring(0, sp);
        var v = p.substring(sp + 1).replace(/"/g, '').trim();
        pairs.push({ key: k, val: v });
      }
      if (pairs.length >= 5) break;
    }
    return pairs;
  }

  function computeStats(recs) {
    var totalLen = 0, minLen = Infinity, maxLen = 0;
    var typeCounts = {};
    for (var i = 0; i < recs.length; i++) {
      var len = regionLen(recs[i]);
      totalLen += len;
      if (len < minLen) minLen = len;
      if (len > maxLen) maxLen = len;
      var t = recs[i][2];
      typeCounts[t] = (typeCounts[t] || 0) + 1;
    }
    if (recs.length === 0) minLen = 0;
    return { total: totalLen, min: minLen, max: maxLen,
             avg: recs.length > 0 ? Math.round(totalLen / recs.length) : 0,
             typeCounts: typeCounts };
  }

  function applyFilter() {
    var ft = filterText.toLowerCase();
    filteredRecords = allRecords.filter(function(rec) {
      if (filterChrom && rec[0] !== filterChrom) return false;
      if (filterType && rec[2] !== filterType) return false;
      if (ft) {
        var match = false;
        for (var i = 0; i < rec.length; i++) {
          if (rec[i].toLowerCase().indexOf(ft) >= 0) { match = true; break; }
        }
        if (!match) return false;
      }
      return true;
    });
    currentPage = 0;
  }

  function doSort(col) {
    if (sortCol === col) { sortAsc = !sortAsc; } else { sortCol = col; sortAsc = true; }
    filteredRecords.sort(function(a, b) {
      var va = a[col] || '';
      var vb = b[col] || '';
      if (col === 3 || col === 4 || col === 5) {
        var na = parseFloat(va);
        var nb = parseFloat(vb);
        if (!isNaN(na) && !isNaN(nb)) return sortAsc ? na - nb : nb - na;
      }
      return sortAsc ? va.localeCompare(vb) : vb.localeCompare(va);
    });
    currentPage = 0;
  }

  function renderFeatureBadge(type) {
    var cls = FEATURE_COLORS[type.toLowerCase()] || 'feature-other';
    return '<span class="feature-badge ' + cls + '">' + type + '</span>';
  }

  function renderAttrs(str) {
    var pairs = parseAttrs(str);
    if (pairs.length === 0) return '.';
    var html = '';
    for (var i = 0; i < pairs.length; i++) {
      html += '<span class="attr-tag"><b>' + pairs[i].key + '</b>=' + pairs[i].val + '</span>';
    }
    return html;
  }

  function render() {
    // Target the #__plugin_content__ div if it exists (tab mode), else rootEl
    var target = (rootEl && rootEl.querySelector('#__plugin_content__')) || rootEl;
    if (!target) return;
    var stats = computeStats(filteredRecords);
    var chroms = getUniqueCol(allRecords, 0);
    var types = getUniqueCol(allRecords, 2);
    var totalPages = Math.max(1, Math.ceil(_totalRecords / PAGE_SIZE));
    var startIdx = currentPage * PAGE_SIZE;
    var pageRecs = filteredRecords;

    var html = '<div class="gff-plugin">';

    // Summary
    html += '<div class="gff-summary">';
    html += '<span class="stat"><b>' + formatNum(_totalRecords) + '</b> features</span>';
    html += '<span class="stat"><b>' + chroms.length + '</b> chromosomes</span>';
    html += '<span class="stat"><b>' + types.length + '</b> feature types</span>';
    html += '<span class="stat">Avg length: <b>' + formatNum(stats.avg) + ' bp</b></span>';
    if (filteredRecords.length !== allRecords.length) {
      html += '<span class="stat" style="color:#c62828">(' + formatNum(allRecords.length - filteredRecords.length) + ' filtered out)</span>';
    }
    html += '</div>';

    // Controls
    html += '<div class="gff-controls">';
    html += '<input type="text" id="gffFilter" placeholder="Search features..." value="' + filterText.replace(/"/g, '&quot;') + '">';
    html += '<select id="gffChromFilter"><option value="">All chromosomes</option>';
    for (var ci = 0; ci < chroms.length; ci++) {
      html += '<option value="' + chroms[ci] + '"' + (chroms[ci] === filterChrom ? ' selected' : '') + '>' + chroms[ci] + '</option>';
    }
    html += '</select>';
    html += '<select id="gffTypeFilter"><option value="">All types</option>';
    for (var ti = 0; ti < types.length; ti++) {
      html += '<option value="' + types[ti] + '"' + (types[ti] === filterType ? ' selected' : '') + '>' + types[ti] + '</option>';
    }
    html += '</select>';
    html += '</div>';

    // Table
    html += '<div class="gff-table-wrap" style="max-height:500px;overflow:auto;">';
    html += '<table class="gff-table"><thead><tr>';
    html += '<th>#</th>';
    for (var hi = 0; hi < GFF_HEADERS.length; hi++) {
      var arrow = '';
      if (sortCol === hi) arrow = '<span class="sort-arrow">' + (sortAsc ? '\u25B2' : '\u25BC') + '</span>';
      html += '<th data-col="' + hi + '">' + GFF_HEADERS[hi] + arrow + '</th>';
    }
    html += '<th>length</th>';
    html += '</tr></thead><tbody>';

    for (var ri = 0; ri < pageRecs.length; ri++) {
      var rec = pageRecs[ri];
      html += '<tr>';
      html += '<td style="color:#aaa">' + (startIdx + ri + 1) + '</td>';
      html += '<td>' + '<span class="chr-badge">' + rec[0] + '</span></td>';
      html += '<td>' + (rec[1] || '.') + '</td>';
      html += '<td>' + renderFeatureBadge(rec[2]) + '</td>';
      html += '<td>' + formatNum(parseInt(rec[3], 10) || 0) + '</td>';
      html += '<td>' + formatNum(parseInt(rec[4], 10) || 0) + '</td>';
      html += '<td>' + (rec[5] || '.') + '</td>';
      html += '<td>' + (rec[6] === '+' ? '<span class="strand-plus">+</span>' : rec[6] === '-' ? '<span class="strand-minus">-</span>' : rec[6] || '.') + '</td>';
      html += '<td>' + (rec[7] || '.') + '</td>';
      html += '<td>' + renderAttrs(rec[8]) + '</td>';
      html += '<td><span class="region-len">' + formatNum(regionLen(rec)) + ' bp</span></td>';
      html += '</tr>';
    }
    html += '</tbody></table></div>';

    // Pagination
    if (totalPages > 1) {
      html += '<div class="gff-pagination">';
      html += '<button data-page="prev">&laquo; Prev</button>';
      var startP = Math.max(0, currentPage - 3);
      var endP = Math.min(totalPages, startP + 7);
      if (startP > 0) html += '<button data-page="0">1</button><span>...</span>';
      for (var p = startP; p < endP; p++) {
        html += '<button data-page="' + p + '"' + (p === currentPage ? ' class="current"' : '') + '>' + (p + 1) + '</button>';
      }
      if (endP < totalPages) html += '<span>...</span><button data-page="' + (totalPages - 1) + '">' + totalPages + '</button>';
      html += '<button data-page="next">Next &raquo;</button>';
      html += '<span class="page-info">Page ' + (currentPage + 1) + ' of ' + totalPages + '</span>';
      html += '</div>';
    }

    html += '</div>';
    var __sf = target.querySelector('#gffFilter');
    var __sfFocused = !!__sf && document.activeElement === __sf;
    var __sfS = __sfFocused ? __sf.selectionStart : null;
    var __sfE = __sfFocused ? __sf.selectionEnd : null;
    target.innerHTML = html;

    // Events
    var fi = target.querySelector('#gffFilter');
    if (fi) fi.addEventListener('input', function() { filterText = this.value; applyFilter(); render(); });
    if (fi && __sfFocused) { fi.focus(); try { fi.setSelectionRange(__sfS, __sfE); } catch (e) {} }
    var cs = target.querySelector('#gffChromFilter');
    if (cs) cs.addEventListener('change', function() { filterChrom = this.value; applyFilter(); render(); });
    var ts = target.querySelector('#gffTypeFilter');
    if (ts) ts.addEventListener('change', function() { filterType = this.value; applyFilter(); render(); });
    var ths = target.querySelectorAll('.gff-table th[data-col]');
    for (var i = 0; i < ths.length; i++) {
      ths[i].addEventListener('click', function() { doSort(parseInt(this.getAttribute('data-col'), 10)); render(); });
    }
    var pbs = target.querySelectorAll('.gff-pagination button');
    for (var i = 0; i < pbs.length; i++) {
      pbs[i].addEventListener('click', function() {
        var pg = this.getAttribute('data-page');
        var tp = Math.ceil(_totalRecords / PAGE_SIZE);
        if (pg === 'prev') { if (currentPage > 0) _loadPage(currentPage - 1); }
        else if (pg === 'next') { if (currentPage < tp - 1) _loadPage(currentPage + 1); }
        else { _loadPage(parseInt(pg, 10)); }
      });
    }
  }

  // ── IGV.js integration ──
  var KNOWN_GENOMES = [
    {id:'hg38', label:'Human (GRCh38/hg38)'},
    {id:'hg19', label:'Human (GRCh37/hg19)'},
    {id:'mm39', label:'Mouse (GRCm39/mm39)'},
    {id:'mm10', label:'Mouse (GRCm38/mm10)'},
    {id:'rn7',  label:'Rat (mRatBN7.2/rn7)'},
    {id:'rn6',  label:'Rat (Rnor_6.0/rn6)'},
    {id:'dm6',  label:'Fruit fly (BDGP6/dm6)'},
    {id:'ce11', label:'C. elegans (WBcel235/ce11)'},
    {id:'danRer11', label:'Zebrafish (GRCz11/danRer11)'},
    {id:'sacCer3',  label:'Yeast (sacCer3)'},
    {id:'tair10',   label:'Arabidopsis (TAIR10)'},
    {id:'galGal6',  label:'Chicken (GRCg6a/galGal6)'}
  ];
  var _igvRef = null;
  var _igvMode = 'data';
  var _selectedGenome = null;
  var _igvBrowser = null;

  // Minimum width of the region IGV opens at, so a single narrow feature still
  // lands in a readable window rather than a few pixels wide.
  var IGV_MIN_WINDOW = 10000;

  function _escapeHtml(str) {
    return String(str).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;');
  }

  // The reference arrives either as a genome ID, a bare filename, or a full
  // path (show_results passes whatever the caller supplied). /file/ is keyed by
  // filename alone, so strip any directory part.
  function _refUrl(ref) {
    var base = String(ref).replace(/\\/g, '/').split('/').pop();
    return '/file/' + encodeURIComponent(base);
  }

  function _disposeIgvBrowser() {
    if (_igvBrowser) {
      // The host never calls destroy(), and igv.js keeps every browser it
      // creates in a module-level list. Without this, each tab switch leaks a
      // browser plus its listeners and caches.
      try { igv.removeBrowser(_igvBrowser); } catch (e) { /* already detached */ }
      _igvBrowser = null;
    }
  }

  // A 1-byte ranged GET is used rather than HEAD so this works on any server
  // that serves /file/.
  function _probeUrl(url) {
    return fetch(url, { headers: { Range: 'bytes=0-0' } })
      .then(function(r) { return r.ok ? url : null; })
      .catch(function() { return null; });
  }

  function _findIndex(fileUrl, exts) {
    var candidates = [];
    for (var i = 0; i < exts.length; i++) {
      candidates.push(fileUrl + '.' + exts[i]);
      candidates.push(fileUrl.replace(/\.[^.\/]+$/, '.' + exts[i]));
    }
    return candidates.reduce(function(chain, url) {
      return chain.then(function(found) { return found || _probeUrl(url); });
    }, Promise.resolve(null));
  }

  // Without an explicit locus igv.js opens at the whole first chromosome, or
  // the whole genome when the reference has several contigs — features are
  // then sub-pixel. Anchor the initial view on the first record instead.
  function _resolveLocus(filename) {
    // Reuse _fetchPage so a .gz file's first record comes from the same
    // browser-side stream as its table, not the server /data/ endpoint.
    return Promise.resolve(_fetchPage(filename, 0))
      .then(function(d) {
        var rec = d && d.rows && d.rows[0];
        if (!rec) return null;
        var seqid = rec[0];
        var start = parseInt(rec[3], 10);   // GFF start is 1-based
        var end = parseInt(rec[4], 10);
        if (!seqid || isNaN(start)) return null;
        if (isNaN(end) || end < start) end = start;
        var pad = Math.max(0, Math.floor((IGV_MIN_WINDOW - (end - start)) / 2));
        return seqid + ':' + Math.max(1, start - pad) + '-' + (end + pad);
      })
      .catch(function() { return null; });
  }

  // The plugin handles .gff/.gff3 and .gtf, which use incompatible attribute
  // syntax (ID=x vs gene_id "x"). Feeding a GTF to the gff3 parser silently
  // mangles feature names, so pick the parser from the extension.
  function _trackFormatFor(filename) {
    // Ignore a trailing .gz so "genes.gtf.gz" still picks the gtf parser.
    var name = String(filename).toLowerCase().replace(/\.gz$/, '');
    var ext = name.split('.').pop();
    return ext === 'gtf' ? 'gtf' : 'gff3';
  }

  function _fetchReference() {
    return fetch('/api/reference').then(function(r) { return r.json(); })
      .then(function(d) { _igvRef = d.reference || null; })
      .catch(function() { _igvRef = null; });
  }

  // igv.js ships inside the plugin so the viewer works on machines with no
  // internet access. The CDN stays as a fallback for installs that predate the
  // bundled copy.
  var IGV_LOCAL = '/plugin/gff-viewer/igv.min.js';
  var IGV_CDN = 'https://cdn.jsdelivr.net/npm/igv@3/dist/igv.min.js';

  function _loadIgvJs() {
    if (window.igv) return Promise.resolve();
    function load(src) {
      return new Promise(function(resolve, reject) {
        var s = document.createElement('script');
        s.src = src;
        s.onload = function() { resolve(); };
        s.onerror = function() { reject(new Error('Failed to load ' + src)); };
        document.head.appendChild(s);
      });
    }
    return load(IGV_LOCAL).catch(function() { return load(IGV_CDN); });
  }

  function _buildGenomeDropdown() {
    var current = _selectedGenome || _igvRef || '';
    var refLabel = _igvRef ? String(_igvRef).replace(/\\/g, '/').split('/').pop() : '';
    var html = '<span style="font-size:12px;color:#888;font-weight:500;margin-right:4px">Reference:</span>';
    html += '<select id="__igv_genome_select__" style="font-size:12px;padding:4px 8px;max-width:220px;border:1px solid #ddd;border-radius:4px">';
    html += '<option value="' + _escapeHtml(_igvRef || '') + '"' + (current === _igvRef ? ' selected' : '') + '>' + _escapeHtml(refLabel || 'none') + '</option>';
    KNOWN_GENOMES.forEach(function(g) {
      if (g.id !== _igvRef) {
        html += '<option value="' + g.id + '"' + (current === g.id ? ' selected' : '') + '>' + g.label + '</option>';
      }
    });
    html += '</select>';
    return html;
  }

  function _renderIgv(container, fileUrl, filename, trackType, trackFormat) {
    _disposeIgvBrowser();
    container.innerHTML = '';
    var div = document.createElement('div');
    div.className = 'ap-loading';
    div.textContent = 'Loading...';
    container.appendChild(div);

    var activeRef = _selectedGenome || _igvRef;
    var knownIds = KNOWN_GENOMES.map(function(g) { return g.id; });
    var isKnownGenome = knownIds.indexOf(activeRef) >= 0;

    return Promise.all([
      _loadIgvJs(),
      _resolveLocus(filename),
      isKnownGenome ? Promise.resolve(null) : _findIndex(_refUrl(activeRef), ['fai']),
      /\.gz$/i.test(fileUrl) ? _findIndex(fileUrl, ['tbi', 'csi']) : Promise.resolve(null)
    ]).then(function(results) {
      var locus = results[1], refIndex = results[2], trackIndex = results[3];
      // The user may have switched tabs while the probes were in flight.
      if (!div.isConnected) return;
      div.textContent = '';
      div.className = '';

      var opts = {};
      if (isKnownGenome) {
        opts.genome = activeRef;
      } else {
        opts.reference = { fastaURL: _refUrl(activeRef) };
        if (refIndex) {
          // Indexed means igv.js range-reads the FASTA instead of pulling the
          // whole file into memory — the difference between a few KB and the
          // entire reference.
          opts.reference.indexURL = refIndex;
          opts.reference.indexed = true;
        } else {
          opts.reference.indexed = false;
        }
      }
      if (locus) opts.locus = locus;
      var track = { type: trackType, format: trackFormat, url: fileUrl, name: filename };
      if (trackIndex) track.indexURL = trackIndex;
      opts.tracks = [track];

      // Returned, not fire-and-forget: a rejected createBrowser used to become
      // an unhandled rejection and leave a blank pane with no explanation.
      return igv.createBrowser(div, opts).then(function(browser) {
        _igvBrowser = browser;
      });
    }).catch(function(e) {
      container.innerHTML = '<div style="color:red;padding:16px;">IGV Error: ' +
        _escapeHtml(e && e.message ? e.message : String(e)) + '</div>';
    });
  }

  var TRACK_TYPE = 'annotation';

  var _totalRecords = 0;
  var _currentFilename = '';
  var _savedFileUrl = '';

  function _isGz(name) { return /\.gz$/i.test(name); }

  function _ensureBgzf() {
    if (window.AutoPipeBgzf) return Promise.resolve();
    return new Promise(function(resolve) {
      var el = document.createElement('script');
      el.src = '/plugin/gff-viewer/bgzf.js';
      el.onload = function() { resolve(); };
      el.onerror = function() { resolve(); };
      document.head.appendChild(el);
    });
  }

  var _gzCursor = null;

  // A .gff.gz is bgzipped text; decode it in the browser over /file/ Range
  // requests so no server tool is needed and large files stream a page at a
  // time. Plain .gff keeps using /data/ (grep/sed on the server).
  function _fetchPage(filename, page) {
    if (_isGz(filename)) {
      return _ensureBgzf().then(function() {
        if (window.AutoPipeBgzf && window.AutoPipeBgzf.available) {
          return _fetchPageGz(filename, page);
        }
        return _fetchPageServer(filename, page);
      });
    }
    return _fetchPageServer(filename, page);
  }

  function _fetchPageServer(filename, page) {
    return fetch('/data/' + encodeURIComponent(filename) + '?page=' + page + '&page_size=' + PAGE_SIZE)
      .then(function(resp) { return resp.json(); });
  }

  function _isComment(l) { return l.charAt(0) === '#'; }

  function _fetchPageGz(filename, page) {
    var fileUrl = _savedFileUrl || ('/file/' + encodeURIComponent(filename));
    var reuse = _gzCursor && _gzCursor.name === filename && _gzCursor.page === page - 1;
    var start;
    if (reuse) {
      start = Promise.resolve(_gzCursor);
    } else {
      var rd = window.AutoPipeBgzf.lineReader(fileUrl);
      _gzCursor = { name: filename, page: -1, rd: rd };
      start = _skipRows(_gzCursor, page * PAGE_SIZE).then(function() { return _gzCursor; });
    }
    return start.then(function(cur) {
      return _takeRows(cur, PAGE_SIZE).then(function(rows) {
        cur.page = page;
        return {
          rows: rows,
          total: page * PAGE_SIZE + rows.length,
          page: page,
          page_size: PAGE_SIZE
        };
      });
    });
  }

  // Comment/track lines are skipped so they never count as records.
  function _takeRows(cur, n) {
    var rows = [];
    function pull() {
      if (rows.length >= n) return Promise.resolve(rows);
      return cur.rd.readLines(n - rows.length + 4).then(function(lines) {
        if (!lines.length) return rows;
        for (var i = 0; i < lines.length && rows.length < n; i++) {
          var l = lines[i];
          if (l.length && !_isComment(l)) rows.push(l.split('\t'));
        }
        if (cur.rd.state.eof && rows.length < n) return rows;
        return pull();
      });
    }
    return pull();
  }

  function _skipRows(cur, n) {
    if (n <= 0) return Promise.resolve();
    return _takeRows(cur, n).then(function() {});
  }

  function _loadPage(page) {
    var target = (rootEl && rootEl.querySelector('#__plugin_content__')) || rootEl;
    if (!target) return;
    target.innerHTML = '<div class="ap-loading">Loading...</div>';

    _fetchPage(_currentFilename, page).then(function(data) {
      if (data.error) {
        target.innerHTML = '<p style="color:red;padding:16px;">Error: ' + data.error + '</p>';
        return;
      }
      _totalRecords = data.total || _totalRecords;
      currentPage = page;
      var text = '';
      if (data.rows) {
        for (var i = 0; i < data.rows.length; i++) {
          var row = data.rows[i];
          text += (Array.isArray(row) ? row.join('\t') : row) + '\n';
        }
      }
      allRecords = parse(text);
      filteredRecords = allRecords.slice();
      sortCol = -1; sortAsc = true; filterText = ''; filterChrom = ''; filterType = '';
      render();
    }).catch(function(err) {
      target.innerHTML = '<p style="color:red;padding:16px;">Error: ' + err.message + '</p>';
    });
  }

  function _renderData(container, fileUrl, filename) {
    container.innerHTML = '<div class="ap-loading">Loading...</div>';
    allRecords = []; filteredRecords = []; sortCol = -1; sortAsc = true;
    currentPage = 0; filterText = ''; filterChrom = ''; filterType = '';
    _currentFilename = filename;
    _loadPage(0);
  }

  function _showView(container, fileUrl, filename) {
    // Every path through here replaces container.innerHTML, detaching any live
    // IGV browser — drop it before the DOM goes away.
    _disposeIgvBrowser();
    if (_igvRef) {
      var tabsHtml = '<div style="display:flex;gap:4px;margin-bottom:12px">';
      tabsHtml += '<button id="__tab_data__" style="padding:6px 16px;border:1px solid #ddd;border-radius:4px;cursor:pointer;font-size:13px;' + (_igvMode === 'data' ? 'background:#007bff;color:white;border-color:#007bff' : 'background:#f8f8f8') + '">Data</button>';
      tabsHtml += '<button id="__tab_igv__" style="padding:6px 16px;border:1px solid #ddd;border-radius:4px;cursor:pointer;font-size:13px;' + (_igvMode === 'igv' ? 'background:#007bff;color:white;border-color:#007bff' : 'background:#f8f8f8') + '">IGV</button>';
      tabsHtml += '</div>';
      if (_igvMode === 'igv') tabsHtml += _buildGenomeDropdown();
      container.innerHTML = tabsHtml + '<div id="__plugin_content__"></div>';

      container.querySelector('#__tab_data__').onclick = function() { _igvMode = 'data'; _showView(container, fileUrl, filename); };
      container.querySelector('#__tab_igv__').onclick = function() { _igvMode = 'igv'; _showView(container, fileUrl, filename); };
      var genomeSelect = container.querySelector('#__igv_genome_select__');
      if (genomeSelect) genomeSelect.onchange = function() { _selectedGenome = this.value; _showView(container, fileUrl, filename); };

      var content = container.querySelector('#__plugin_content__');
      if (_igvMode === 'igv') {
        _renderIgv(content, fileUrl, filename, TRACK_TYPE, _trackFormatFor(filename));
      } else {
        _renderData(content, fileUrl, filename);
      }
    } else {
      _renderData(container, fileUrl, filename);
    }
  }

  window.AutoPipePlugin = {
    render: function(container, fileUrl, filename) {
      // The host caches the plugin instance and only ever calls render(), so
      // this is the one reliable teardown point between files.
      _disposeIgvBrowser();
      _savedFileUrl = fileUrl;
      _currentFilename = filename;
      _gzCursor = null;
      rootEl = container;
      rootEl.innerHTML = '<div class="ap-loading">Loading...</div>';
      _igvMode = 'data';
      _selectedGenome = null;

      _fetchReference().then(function() {
        _showView(container, fileUrl, filename);
      });
    },
    destroy: function() { _disposeIgvBrowser(); allRecords = []; filteredRecords = []; rootEl = null; }
  };
})();
