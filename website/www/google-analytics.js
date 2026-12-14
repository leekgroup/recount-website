// Google Analytics (GA4) for the recount2 website. It replaces the
// Universal Analytics tag (UA-78422749-1), which Google stopped processing in
// July 2023. gtag() is always defined, so app.js can call it, but the tag is
// only loaded on shinyapps.io, so local testing isn't counted.
var recount2MeasurementId = 'G-3TH8324PW3';

window.dataLayer = window.dataLayer || [];
function gtag() { dataLayer.push(arguments); }

if (/(^|\.)shinyapps\.io$/.test(window.location.hostname)) {
    gtag('js', new Date());
    gtag('config', recount2MeasurementId);
    var gtagScript = document.createElement('script');
    gtagScript.async = true;
    gtagScript.src = 'https://www.googletagmanager.com/gtag/js?id=' +
        recount2MeasurementId;
    document.head.appendChild(gtagScript);
}
