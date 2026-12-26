// ```javascript
// document.addEventListener("DOMContentLoaded", function () {
//     localStorage.setItem("documenter-theme", "catppuccin-mocha");
// });
// ```

(function () {
    const theme = "documenter-dark";

    // Apply the theme before the page renders
    if (localStorage.getItem("documenter-theme") !== theme) {
        localStorage.setItem("documenter-theme", theme);
    }

    // Enforce the theme immediately on page load
    document.documentElement.setAttribute("data-theme", theme);
})();

// ```javascript
// document.addEventListener("DOMContentLoaded", function () {
//     document.querySelectorAll("html.theme--catppuccin-mocha a").forEach(el => {
//         el.addEventListener("mouseover", function () {
//             if (getComputedStyle(this).color === "rgb(137, 220, 235)") { // #89dceb in RGB
//                 this.style.color = "#4493f8";
//             }
//         });
//
//         el.addEventListener("mouseout", function () {
//             this.style.color = ""; // Resets to default when not hovered
//         });
//     });
// });
// ```

// A previous or next link to another section of the menu shows the name of that section.
document.addEventListener("DOMContentLoaded", function () {
    const section = (item) => item.closest("ul.docs-menu > li");
    const current = document.querySelector("ul.docs-menu li.is-active");
    if (!current) return;
    const items = [...document.querySelectorAll("ul.docs-menu a.tocitem")];
    document.querySelectorAll(".docs-footer-prevpage, .docs-footer-nextpage").forEach((link) => {
        const item = items.find((a) => a.href === link.href);
        if (!item || section(item) === section(current)) return;
        const name = section(item).querySelector(".tocitem").textContent;
        link.title = item.textContent;
        link.textContent = link.matches(".docs-footer-prevpage") ? `« ${name}` : `${name} »`;
    });
});
