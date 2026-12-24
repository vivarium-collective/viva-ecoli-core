// viewer.js — the param-db-viewer panel.
//
// Browses the content-addressed parameter DB: a left list of config bundles (the
// audit), and a right pane with a key_path search + a lazily-expanded tree, so a
// huge bundle (ecoli-metabolism, ~262K nodes) is never loaded whole.
//
// The dock calls the panel entry `mountParamDbViewer(ctx)` with `ctx.el` (the
// mount element) and `ctx.api(path)` (fetch JSON from /api/plugins/param-db-viewer).
// Every call is fail-soft.
(function (global) {
  'use strict';

  var DOC = global.document;
  var API_BASE = '/api/plugins/param-db-viewer';

  function el(tag, cls, txt) {
    var d = DOC.createElement(tag);
    if (cls) d.className = cls;
    if (txt != null) d.textContent = txt;
    return d;
  }

  function api(ctx, path) {
    // The host's ctx.api joins apiBase + path with NO separator, and the
    // convention is a leading-slash path (ctx.api('/viewers')). Normalize here
    // so call sites can pass bare paths and both the live + fallback paths work.
    var p = path.charAt(0) === '/' ? path : '/' + path;
    if (ctx && typeof ctx.api === 'function') return Promise.resolve(ctx.api(p));
    return fetch(API_BASE + p).then(function (r) { return r.json(); });
  }

  function fmt(v) {
    return typeof v === 'object' ? JSON.stringify(v) : String(v);
  }

  function mountParamDbViewer(ctx) {
    var root = (ctx && ctx.el) || DOC.body;
    root.innerHTML = '';
    root.classList.add('pdbv');
    var left = el('div', 'pdbv-list');
    var right = el('div', 'pdbv-detail');
    right.appendChild(el('div', 'pdbv-hint', 'Select a parameter bundle →'));
    root.appendChild(left);
    root.appendChild(right);

    api(ctx, 'configs').then(function (resp) {
      if (!resp || !resp.configs || !resp.configs.length) {
        left.appendChild(el('div', 'pdbv-empty',
          (resp && resp.notice) || 'No parameter DB for this workspace.'));
        return;
      }
      resp.configs.forEach(function (c) {
        var row = el('div', 'pdbv-bundle');
        row.appendChild(el('span', 'pdbv-name', c.name));
        row.appendChild(el('span', 'pdbv-meta',
          Number(c.node_count).toLocaleString() + ' nodes'
          + (c.consumer_process ? ' · ' + c.consumer_process : '')
          + (c.has_arrays ? ' · arrays' : '')));
        row.addEventListener('click', function () {
          Array.prototype.forEach.call(left.children, function (x) {
            x.classList.remove('sel');
          });
          row.classList.add('sel');
          openBundle(ctx, right, c.name);
        });
        left.appendChild(row);
      });
    }).catch(function (e) {
      left.appendChild(el('div', 'pdbv-empty', 'Error loading bundles: ' + e));
    });
  }

  function openBundle(ctx, right, name) {
    right.innerHTML = '';
    right.appendChild(el('div', 'pdbv-title', name));
    var search = el('input', 'pdbv-search');
    search.type = 'search';
    search.placeholder = 'search key paths in ' + name + '…';
    right.appendChild(search);
    var results = el('div', 'pdbv-results');
    var tree = el('div', 'pdbv-tree');
    right.appendChild(results);
    right.appendChild(tree);

    loadChildren(ctx, tree, name, 'root', 0);

    var timer;
    search.addEventListener('input', function () {
      clearTimeout(timer);
      var q = search.value.trim();
      timer = setTimeout(function () {
        if (!q) { results.innerHTML = ''; tree.style.display = ''; return; }
        tree.style.display = 'none';
        api(ctx, 'config/' + encodeURIComponent(name) + '/search?q='
          + encodeURIComponent(q) + '&limit=200').then(function (r) {
          results.innerHTML = '';
          (r.matches || []).forEach(function (m) {
            results.appendChild(el('div', 'pdbv-match',
              m.key_path + '  [' + m.kind + ']'));
          });
          if (!r.matches || !r.matches.length) {
            results.appendChild(el('div', 'pdbv-empty', 'no matches'));
          } else if (r.truncated) {
            results.appendChild(el('div', 'pdbv-trunc',
              '… first ' + r.limit + ' shown'));
          }
        });
      }, 200);
    });
  }

  function loadChildren(ctx, container, name, parent, depth) {
    api(ctx, 'config/' + encodeURIComponent(name) + '/children?parent='
      + encodeURIComponent(parent)).then(function (r) {
      (r.nodes || []).forEach(function (n) {
        var node = el('div', 'pdbv-node');
        node.style.paddingLeft = (depth * 14 + 4) + 'px';
        var label = el('span', 'pdbv-key',
          (n.has_children ? '▸ ' : '   ') + n.label);
        node.appendChild(label);
        if (n.preview != null) {
          node.appendChild(el('span', 'pdbv-val', ' = ' + fmt(n.preview)));
        }
        node.appendChild(el('span', 'pdbv-kind', n.kind));
        container.appendChild(node);

        if (n.has_children) {
          var kids = el('div', 'pdbv-kids');
          kids.style.display = 'none';
          container.appendChild(kids);
          var open = false;
          label.style.cursor = 'pointer';
          label.addEventListener('click', function () {
            open = !open;
            kids.style.display = open ? '' : 'none';
            label.textContent = (open ? '▾ ' : '▸ ') + n.label;
            if (open && !kids.dataset.loaded) {
              kids.dataset.loaded = '1';
              loadChildren(ctx, kids, name, n.node_id, depth + 1);
            }
          });
        }
      });
    });
  }

  global.mountParamDbViewer = mountParamDbViewer;
})(typeof window !== 'undefined' ? window : this);
