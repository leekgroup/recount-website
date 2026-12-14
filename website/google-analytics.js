// Google Analytics (GA4) for the recount2 website. It replaces the
// Universal Analytics tag (UA-78422749-1), which Google stopped processing in
// July 2023. The tag is only loaded on shinyapps.io, so local testing isn't
// counted, and nothing is loaded while recount2MeasurementId is empty.
var recount2MeasurementId = 'G-3TH8324PW3';

window.dataLayer = window.dataLayer || [];
function gtag() { dataLayer.push(arguments); }

// The links on this website (in ui.R and in meta_web.Rdata) call the retired
// analytics.js function when clicked, as in
// ga('send', 'event', 'click', 'link', 'bioc-recount', 1). Send those clicks
// to GA4 as link_click events with the link name (such as bioc-recount).
function ga(command, hitType, category, action, label) {
    if (command === 'send' && hitType === 'event') {
        gtag('event', 'link_click', { link_name: label });
    }
}

if (recount2MeasurementId !== '' &&
    /(^|\.)shinyapps\.io$/.test(window.location.hostname)) {
    gtag('js', new Date());
    gtag('config', recount2MeasurementId);
    var gtagScript = document.createElement('script');
    gtagScript.async = true;
    gtagScript.src = 'https://www.googletagmanager.com/gtag/js?id=' +
        recount2MeasurementId;
    document.head.appendChild(gtagScript);
}

// Which tabs are opened, and when the list of studies is downloaded
document.addEventListener('DOMContentLoaded', function () {
    var $ = window.jQuery;
    if (!$) return;
    $(document).on('shown.bs.tab', '.navbar a', function (e) {
        gtag('event', 'view_tab', { tab: $(e.target).text().trim() });
    });
    $(document).on('click', '#downloadData', function () {
        gtag('event', 'download_list', { list: 'studies' });
    });
});
