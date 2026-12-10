"user strict";

// Preloader
$(window).on("load", function () {
    $(".preloader").fadeOut(1000);
});

// Menu Click Event
let trigger = $(".header-trigger");
let dropdown = $(".menu");
if (trigger || dropdown) {
    trigger.each(function () {
        $(this).on("click", function (e) {
            e.stopPropagation();
            dropdown.slideToggle();
            trigger.toggleClass("active");
        });
    });
    dropdown.each(function () {
        $(this).on("click", function (e) {
            e.stopPropagation();
        });
    });
    $(document).on("click", function () {
        if (parseInt(screenSize) < parseInt(991)) {
            dropdown.slideUp();
            trigger.removeClass("active");
        }
    });
}

// Submenu Click Event
$(".menu .menu-item .menu-link").on("click", function (e) {
    if (parseInt(screenSize) < parseInt(991)) {
        $(this).siblings(".sub-menu").slideToggle();
    }
});

//Menu Dropdown
$("ul>li>.sub-menu").parent("li").addClass("has-submenu");

// Detect Screen Size
let screenSize = window.innerWidth;
window.addEventListener("resize", function (e) {
    screenSize = window.innerWidth;
});

// Sticky Menu
var header = document.querySelector(".header");
if (header) {
    window.addEventListener("scroll", function () {
        header.classList.toggle("sticky", window.scrollY > 0);
    });
}

// Scroll To Top Event
var scrollTop = $(".scrollToTop");
$(window).on("scroll", function () {
    if ($(this).scrollTop() < 500) {
        scrollTop.removeClass("active");
    } else {
        scrollTop.addClass("active");
    }
});

// Click event to scroll to top
$(".scrollToTop").on("click", function () {
    $("html, body").animate(
        {
            scrollTop: 0,
        },
        300
    );
    return false;
});

// Slider Part
$(".otherpage-slider").slick({
    fade: false,
    slidesToShow: 1,
    slidesToScroll: 1,
    infinite: true,
    autoplay: true,
    pauseOnHover: true,
    centerMode: false,
    dots: true,
    arrows: false,
    nextArrow: '<i class="las la-arrow-right arrow-right"></i>',
    prevArrow: '<i class="las la-arrow-left arrow-left"></i> ',
});
