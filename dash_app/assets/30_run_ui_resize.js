(function () {
  "use strict";

  function getLayout() {
    return document.getElementById("run-tab-layout");
  }

  function getDivider() {
    return document.getElementById("run-pane-divider");
  }

  function saveWidth(width) {
    try {
      window.localStorage.setItem("run-ui-right-width", String(Math.round(width)));
    } catch (e) {}
  }

  function loadWidth() {
    try {
      var raw = window.localStorage.getItem("run-ui-right-width");
      if (!raw) return null;
      var num = Number(raw);
      if (!Number.isFinite(num)) return null;
      return num;
    } catch (e) {
      return null;
    }
  }

  function minRightWidth(layout) {
    return layout.dataset.sidebar ? 232 : 300;
  }

  function maxRightWidth(layout) {
    var layoutW = layout ? layout.getBoundingClientRect().width : window.innerWidth;
    return Math.max(minRightWidth(layout), Math.min(Math.round(window.innerWidth * 0.8), Math.round(layoutW - 360)));
  }

  function clampRightWidth(layout, width) {
    var minW = minRightWidth(layout);
    var maxW = maxRightWidth(layout);
    var rightW = Number(width) || minW;
    if (rightW < minW) rightW = minW;
    if (rightW > maxW) rightW = maxW;
    return rightW;
  }

  function applyRightWidth(layout, width) {
    var size = Math.round(width) + "px";
    // The sidebar can expand after a saved pane width has been restored.
    if (layout.dataset.sidebar) size = "min(" + size + ",max(232px,calc(100% - 425px)))";
    layout.style.gridTemplateColumns = "minmax(0,1fr) 8px " + size;
  }

  function bindDivider() {
    var divider = getDivider();
    var layout = getLayout();
    if (!divider || !layout || divider.dataset.bound === "1") return;
    divider.dataset.bound = "1";

    var dragging = false;

    function startDrag(ev) {
      if (ev.button !== 0 || dragging) return;
      dragging = true;
      // Window listeners belong to this gesture, not every past tab mount.
      window.addEventListener("pointermove", moveDrag);
      window.addEventListener("pointerup", endDrag);
      window.addEventListener("pointercancel", endDrag);
      window.addEventListener("blur", endDrag);
      document.body.classList.add("run-ui-dragging");
      ev.preventDefault();
    }

    function moveDrag(ev) {
      if (!dragging) return;
      if (!layout.isConnected) { endDrag({type: "pointercancel"}); return; }
      var rect = layout.getBoundingClientRect();
      var rightW = clampRightWidth(layout, rect.right - ev.clientX);
      applyRightWidth(layout, rightW);
    }

    function endDrag(ev) {
      if (!dragging) return;
      dragging = false;
      window.removeEventListener("pointermove", moveDrag);
      window.removeEventListener("pointerup", endDrag);
      window.removeEventListener("pointercancel", endDrag);
      window.removeEventListener("blur", endDrag);
      document.body.classList.remove("run-ui-dragging");
      if (ev.type === "pointercancel" || ev.type === "blur" || !layout.isConnected) return;
      var rect = layout.getBoundingClientRect();
      var rightW = clampRightWidth(layout, rect.right - ev.clientX);
      applyRightWidth(layout, rightW);
      saveWidth(rightW);
    }

    divider.addEventListener("pointerdown", startDrag);
  }

  function hydrateWidth() {
    var layout = getLayout();
    if (!layout || layout.dataset.widthHydrated === "1") return;
    layout.dataset.widthHydrated = "1";
    var saved = loadWidth();
    if (saved === null) return;
    applyRightWidth(layout, clampRightWidth(layout, saved));
  }

  function tick() {
    bindDivider();
    hydrateWidth();
  }

  function bindWhenMounted() {
    tick();
    document.addEventListener("click", function (event) {
      if (!event.target.closest || !event.target.closest("#dashboard-tabs .tab, #nav [data-tab]")) return;
      window.requestAnimationFrame(tick);
      window.setTimeout(tick, 0);
    }, true);
    // Programmatic tab selection can replace the divider without a click.
    // This lightweight fallback only queries two fixed ids.
    window.setInterval(tick, 1500);
  }

  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", bindWhenMounted);
  } else {
    bindWhenMounted();
  }
})();
