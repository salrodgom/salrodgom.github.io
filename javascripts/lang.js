(function () {
  'use strict';

  var STORAGE_KEY = 'site-lang';
  var DEFAULT_LANG = 'en';

  function getLang() {
    try {
      return localStorage.getItem(STORAGE_KEY) || DEFAULT_LANG;
    } catch (e) {
      return DEFAULT_LANG;
    }
  }

  function setLang(lang) {
    try { localStorage.setItem(STORAGE_KEY, lang); } catch (e) { /* noop */ }
    document.documentElement.setAttribute('lang', lang);
    // Show elements matching the current language, hide others
    var allEn = document.querySelectorAll('[data-lang="en"]');
    var allEs = document.querySelectorAll('[data-lang="es"]');
    for (var i = 0; i < allEn.length; i++) {
      allEn[i].style.display = lang === 'en' ? '' : 'none';
    }
    for (var j = 0; j < allEs.length; j++) {
      allEs[j].style.display = lang === 'es' ? '' : 'none';
    }
    // Update toggle buttons
    var btns = document.querySelectorAll('.lang-btn');
    for (var k = 0; k < btns.length; k++) {
      btns[k].classList.toggle('active', btns[k].getAttribute('data-set-lang') === lang);
    }
  }

  // Initialise on DOM ready
  document.addEventListener('DOMContentLoaded', function () {
    var entries = document.querySelectorAll('.pub-list > li');
    for (var entryIndex = 0; entryIndex < entries.length; entryIndex++) {
      var summaries = entries[entryIndex].querySelectorAll('.pub-summary');
      if (!summaries.length) continue;

      var details = document.createElement('details');
      details.className = 'pub-details';
      var label = document.createElement('summary');
      var englishLabel = document.createElement('span');
      englishLabel.setAttribute('data-lang', 'en');
      englishLabel.textContent = 'Summary';
      var spanishLabel = document.createElement('span');
      spanishLabel.setAttribute('data-lang', 'es');
      spanishLabel.textContent = 'Resumen';
      label.appendChild(englishLabel);
      label.appendChild(spanishLabel);
      details.appendChild(label);
      summaries[0].parentNode.insertBefore(details, summaries[0]);
      for (var summaryIndex = 0; summaryIndex < summaries.length; summaryIndex++) {
        details.appendChild(summaries[summaryIndex]);
      }
    }

    setLang(getLang());

    // Bind click handlers on language buttons
    var btns = document.querySelectorAll('.lang-btn');
    for (var i = 0; i < btns.length; i++) {
      btns[i].addEventListener('click', function (e) {
        e.preventDefault();
        setLang(this.getAttribute('data-set-lang'));
      });
    }
  });
})();
