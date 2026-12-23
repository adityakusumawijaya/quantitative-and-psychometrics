(function () {
  var ready = false, waiting = false;

  function appDocs() {
    var out = [];
    (function walk(doc) {
      var fr = doc.querySelectorAll('iframe');
      for (var i = 0; i < fr.length; i++) {
        try { var d = fr[i].contentDocument; if (d) { out.push(d); walk(d); } } catch (e) {}
      }
    })(document);
    return out;
  }
  function checkReady() {
    var ds = appDocs();
    for (var i = 0; i < ds.length; i++) {
      if (ds[i].querySelector('.shiny-bound-input, .shiny-bound-output, .navbar, .bslib-page-navbar')) return true;
    }
    return false;
  }

  window.enterCover = function () {
    var el = document.getElementById('kp-cover');
    if (!el) return;
    el.classList.add('is-closing');
    setTimeout(function () { el.classList.add('is-hidden'); }, 520);
  };
  window.openCover = function () {
    var el = document.getElementById('kp-cover');
    if (!el) return;
    el.classList.remove('is-hidden');
    void el.offsetWidth;
    el.classList.remove('is-closing');
  };

  function onClick() {
    if (ready) return window.enterCover();
    waiting = true;
    var btn = document.getElementById('kp-cover-cta');
    var st = document.getElementById('kp-cover-status');
    var skip = document.getElementById('kp-cover-skip');
    btn.disabled = true;
    btn.classList.add('is-loading');
    btn.textContent = 'MEMUAT MESIN R…';
    st.textContent = 'Pertama kali bisa 1–2 menit. Berikutnya lebih cepat.';
    st.hidden = false;
    setTimeout(function () { if (waiting) skip.hidden = false; }, 20000);
  }

  document.addEventListener('DOMContentLoaded', function () {
    var btn = document.getElementById('kp-cover-cta');
    var skip = document.getElementById('kp-cover-skip');
    if (btn) btn.addEventListener('click', onClick);
    if (skip) skip.addEventListener('click', function () { waiting = false; window.enterCover(); });
    var timer = setInterval(function () {
      if (!checkReady()) return;
      ready = true;
      clearInterval(timer);
      if (waiting) { waiting = false; window.enterCover(); }
    }, 500);
  });
})();