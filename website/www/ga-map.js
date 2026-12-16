/* Show a Data Studio map report so it can be read on any screen.
   Each <div class="ga-map"> names the report (data-src), its canvas size in
   pixels (data-canvas="1000x450") and where its parts sit on that canvas
   (data-parts="map:x,y,w,h;table:x,y,w,h"). Wide screens show the whole
   report. Narrow screens show the report at full size, cropped into its parts
   stacked one above the other, each scaled to the screen width. If the report
   layout changes in Data Studio, update data-canvas and data-parts. */
(function () {
  if (window.gaMapInit) return;
  window.gaMapInit = true;
  var NARROW = 760;
  var SANDBOX = "allow-storage-access-by-user-activation allow-scripts allow-same-origin allow-popups allow-popups-to-escape-sandbox";
  function nums(s) { return s.split(/[x,]/).map(Number); }
  function frame(el, title) {
    var f = document.createElement("iframe");
    f.src = el.getAttribute("data-src");
    f.title = title;
    f.loading = "lazy";
    f.setAttribute("frameborder", "0");
    f.setAttribute("allowfullscreen", "");
    f.setAttribute("sandbox", SANDBOX);
    f.style.border = "0";
    return f;
  }
  function fit(el) {
    var fs = el.querySelectorAll("iframe[data-w]");
    for (var i = 0; i < fs.length; i++) {
      var f = fs[i], s = f.parentNode.clientWidth / Number(f.getAttribute("data-w"));
      f.style.transform = "scale(" + s + ") translate(" + -f.getAttribute("data-x") + "px, " + -f.getAttribute("data-y") + "px)";
    }
  }
  function draw(el) {
    var width = el.clientWidth;
    if (!width) return;
    var mode = width < NARROW ? "narrow" : "wide";
    var canvas = nums(el.getAttribute("data-canvas"));
    var title = el.getAttribute("data-title") || "Visitors by country";
    if (el.getAttribute("data-mode") !== mode) {
      el.setAttribute("data-mode", mode);
      el.textContent = "";
      if (mode === "wide") {
        var f = frame(el, title);
        f.style.display = "block";
        f.style.width = "100%";
        f.style.aspectRatio = canvas[0] + " / " + canvas[1];
        el.appendChild(f);
      } else {
        var parts = el.getAttribute("data-parts").split(";");
        for (var i = 0; i < parts.length; i++) {
          var name = parts[i].split(":")[0], p = nums(parts[i].split(":")[1]);
          var box = document.createElement("div");
          box.style.cssText = "position:relative;width:100%;overflow:hidden;aspect-ratio:" + p[2] + " / " + p[3] + (i ? ";margin-top:1.25rem" : "");
          var g = frame(el, title + " (" + name + ")");
          g.style.cssText += ";position:absolute;top:0;left:0;transform-origin:0 0;width:" + canvas[0] + "px;height:" + canvas[1] + "px";
          g.setAttribute("data-x", p[0]);
          g.setAttribute("data-y", p[1]);
          g.setAttribute("data-w", p[2]);
          box.appendChild(g);
          el.appendChild(box);
        }
      }
    }
    if (mode === "narrow") fit(el);
  }
  function init() {
    var els = document.querySelectorAll(".ga-map[data-src]");
    for (var i = 0; i < els.length; i++) {
      (function (el) {
        draw(el);
        if (window.ResizeObserver) new ResizeObserver(function () { draw(el); }).observe(el);
      })(els[i]);
    }
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init); else init();
})();
