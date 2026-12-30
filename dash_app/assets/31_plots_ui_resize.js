(function () {
  "use strict";

  function getLayout() {
    return document.getElementById("plots-tab-layout");
  }

  function getDivider() {
    return document.getElementById("plots-pane-divider");
  }

  function saveWidth(width) {
    try {
      window.localStorage.setItem("plots-ui-right-width", String(Math.round(width)));
    } catch (e) {}
  }

  function notifyResize() {
    try {
      window.dispatchEvent(new Event("resize"));
    } catch (e) {}
  }

  function loadWidth() {
    try {
      var raw = window.localStorage.getItem("plots-ui-right-width");
      if (!raw) return null;
      var num = Number(raw);
      if (!Number.isFinite(num)) return null;
      return num;
    } catch (e) {
      return null;
    }
  }

  function maxRightWidth(layout) {
    if (layout.dataset.sidebar) {
      return Math.max(260, Math.round(layout.getBoundingClientRect().width - 470));
    }
    return Math.max(420, Math.round(window.innerWidth * 0.8));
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
    var minW = 260;
    var maxW = maxRightWidth(layout);

    function startDrag(ev) {
      if (ev.button !== 0 || dragging) return;
      maxW = maxRightWidth(layout);
      dragging = true;
      // Window listeners belong to this gesture, not every past tab mount.
      window.addEventListener("pointermove", moveDrag);
      window.addEventListener("pointerup", endDrag);
      window.addEventListener("pointercancel", endDrag);
      window.addEventListener("blur", endDrag);
      document.body.classList.add("plots-ui-dragging");
      ev.preventDefault();
    }

    function moveDrag(ev) {
      if (!dragging) return;
      if (!layout.isConnected) { endDrag({type: "pointercancel"}); return; }
      var rect = layout.getBoundingClientRect();
      var rightW = rect.right - ev.clientX;
      if (rightW < minW) rightW = minW;
      if (rightW > maxW) rightW = maxW;
      applyRightWidth(layout, rightW);
    }

    function endDrag(ev) {
      if (!dragging) return;
      dragging = false;
      window.removeEventListener("pointermove", moveDrag);
      window.removeEventListener("pointerup", endDrag);
      window.removeEventListener("pointercancel", endDrag);
      window.removeEventListener("blur", endDrag);
      document.body.classList.remove("plots-ui-dragging");
      if (ev.type === "pointercancel" || ev.type === "blur" || !layout.isConnected) return;
      var rect = layout.getBoundingClientRect();
      var rightW = rect.right - ev.clientX;
      if (rightW < minW) rightW = minW;
      if (rightW > maxW) rightW = maxW;
      applyRightWidth(layout, rightW);
      saveWidth(rightW);
      notifyResize();
    }

    divider.addEventListener("pointerdown", startDrag);
  }

  function hydrateWidth() {
    var layout = getLayout();
    if (!layout || layout.dataset.widthHydrated === "1") return;
    layout.dataset.widthHydrated = "1";
    var saved = loadWidth();
    if (saved === null) return;
    var minW = 260;
    var maxW = maxRightWidth(layout);
    var rightW = saved;
    if (rightW < minW) rightW = minW;
    if (rightW > maxW) rightW = maxW;
    applyRightWidth(layout, rightW);
    window.setTimeout(notifyResize, 0);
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
