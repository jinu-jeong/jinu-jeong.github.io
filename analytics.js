(() => {
  const host = document.currentScript.dataset.host;
  if (location.hostname !== host || location.protocol !== 'https:') return;

  const info = document.createElement('button');
  info.type = 'button';
  info.textContent = 'Privacy';
  info.style.cssText = 'font:inherit;color:inherit;background:none;border:none;text-decoration:underline;cursor:pointer;padding:4px 8px';
  const dialog = document.createElement('dialog');
  dialog.style.cssText = 'max-width:min(420px,90vw);margin:auto;color:#182334;background:white;border:1px solid #bbb;border-radius:12px;padding:22px;font:15px/1.5 system-ui;text-align:left';
  dialog.innerHTML = '<strong>Page view statistics</strong><p style="margin:12px 0;color:inherit;font:inherit">Cloudflare estimates your country, region and city from your connection. Our analytics database stores only daily counts by site and approximate location for 90 days. It stores no IP addresses or visitor IDs. Weekly summaries go to the site owner. We use no analytics cookies. To opt out, enable Global Privacy Control or Do Not Track in your browser.</p><form method="dialog"><button style="cursor:pointer;font:inherit;color:inherit;padding:4px 12px">Close</button></form>';
  document.querySelector('footer').append(info);
  document.body.append(dialog);
  info.onclick = () => dialog.showModal();

  if (navigator.globalPrivacyControl || navigator.doNotTrack === '1') return;
  // Honor a prior refusal without setting any new browser storage.
  try { if (localStorage.getItem('analytics-consent-v1') === 'no') return; } catch {}
  function count() {
    fetch('https://jinu-site-stats.jinu-site-stats.workers.dev/view', {
      method:'POST', credentials:'omit', referrerPolicy:'no-referrer',
      redirect:'error', keepalive:true
    }).catch(() => {});
  }
  if (document.prerendering) document.addEventListener('prerenderingchange', count, {once:true});
  else count();
})();
