/* Homepage-only behavior; the legacy theme's unused Slick slider is not loaded. */
window.addEventListener("load", function () {
    jQuery(".preloader").fadeOut(1000);
}, { once: true });
