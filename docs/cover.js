function enterCover() {
  var el = document.getElementById('kp-cover');
  if (!el) return;
  el.classList.add('is-closing');
  setTimeout(function () { el.classList.add('is-hidden'); }, 460);
}
function openCover() {
  var el = document.getElementById('kp-cover');
  if (!el) return;
  el.classList.remove('is-hidden');
  void el.offsetWidth;
  el.classList.remove('is-closing');
}
document.addEventListener('DOMContentLoaded', function () {
  var btn = document.getElementById('kp-cover-cta');
  if (btn) { btn.addEventListener('click', enterCover); btn.focus({ preventScroll: true }); }
});
