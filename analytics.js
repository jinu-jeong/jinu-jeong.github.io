(() => {
  const {measure, host} = document.currentScript.dataset;
  if (location.hostname !== host || location.protocol !== 'https:') return;
  const key = 'analytics-consent-v1';
  const disabled = 'ga-disable-' + measure;
  let loaded = false;
  let choice;
  try { choice = localStorage.getItem(key); } catch {}
  const settings = document.createElement('button');
  settings.type = 'button';
  settings.textContent = 'Privacy';
  settings.style.cssText = 'font:inherit;color:inherit;background:none;border:0;text-decoration:underline;cursor:pointer;padding:4px 8px';
  document.querySelector('footer').append(settings);

  const panel = document.createElement('aside');
  panel.setAttribute('aria-label', 'Analytics preferences');
  panel.style.cssText = 'position:fixed;z-index:9999;bottom:12px;right:12px;width:min(370px,calc(100vw - 24px));box-sizing:border-box;background:white;color:#162538;padding:16px;border:1px solid #ced5de;border-radius:12px;box-shadow:0 6px 26px #10233322;font:14px/1.45 system-ui;max-height:85vh;overflow:auto';
  panel.innerHTML = `<strong style="color:inherit">Optional analytics</strong>
    <p style="margin:6px 0 12px">With your permission, Google Analytics uses cookies to measure visits, approximate location, referrals and interactions with links and demos. Ads are off. Change your choice anytime under Privacy.
    <a style="color:#2149a2;text-decoration:underline" href="https://policies.google.com/technologies/partner-sites" target="_blank" rel="noopener noreferrer">How Google uses data</a></p>
    <div style="display:flex;gap:10px"><button type="button">Decline</button><button type="button">Allow analytics</button></div>`;
  const [no, yes] = panel.querySelectorAll('button');
  for (const b of [no,yes]) b.style.cssText = 'flex:1;padding:9px 4px;border:1px solid #66768a;border-radius:6px;background:#f3f6fa;color:#132b4a;cursor:pointer;font:600 14px system-ui';
  document.body.append(panel);
  settings.onclick = () => { panel.hidden = false; no.focus(); };

  function tag() { window.dataLayer.push(arguments); }
  function apply(value) {
    panel.hidden = value === 'yes' || value === 'no';
    window[disabled] = value !== 'yes';
    if (value !== 'yes') {
      if (loaded) tag('consent','update',{analytics_storage:'denied'});
      if (value === 'no') {
        for (const name of ['_ga','_ga_' + measure.slice(2)]) {
          document.cookie = name + '=; Max-Age=0; Path=/';
          document.cookie = name + '=; Max-Age=0; Path=/; Domain=' + host;
        }
      }
      return;
    }
    if (loaded) {
      tag('consent','update',{analytics_storage:'granted'});
      return;
    }
    loaded = true;
    window.dataLayer = window.dataLayer || [];
    tag('consent','default',{analytics_storage:'granted',ad_storage:'denied',
      ad_user_data:'denied',ad_personalization:'denied'});
    tag('js',new Date());
    tag('config',measure,{allow_google_signals:false,allow_ad_personalization_signals:false,
      cookie_domain:host,page_location:location.origin+location.pathname,
      page_referrer:document.referrer ? new URL(document.referrer).origin : ''});
    const script=document.createElement('script');
    script.async=true;
    script.src='https://www.googletagmanager.com/gtag/js?id='+measure;
    document.head.append(script);
  }
  function choose(value) {
    try { localStorage.setItem(key,value); } catch {}
    apply(value);
    if (value==='no' && loaded) location.reload();
  }
  no.onclick=()=>choose('no');
  yes.onclick=()=>choose('yes');
  window.addEventListener('storage',e=>{if(e.key===key || !e.key) apply(e.newValue);});
  apply(choice);
  function event(name) { if (!window[disabled]) tag('event',name); }
  // Only record named actions, never raw input, URLs or email addresses.
  const controls = {'target-k':'temperature_change','cg-dt':'timestep_change',
    modes:'fluid_modes_change',cms:'solid_dofs_change','pod-modes':'pod_modes_change',
    modulus:'modulus_change',density:'density_change',damping:'damping_change'};
  document.addEventListener('change',e=>{if(Object.hasOwn(controls,e.target.id)) event(controls[e.target.id]);});
  document.addEventListener('click',e=>{
    const link=e.target.closest('a');
    if (link) {
      if (link.protocol==='mailto:') event('email_click');
      else if (link.hostname==='github.com') event('github_click');
      else if (['arxiv.org','doi.org'].includes(link.hostname)) event('paper_click');
      else if (link.hostname==='scholar.google.com') event('scholar_click');
      else if (link.pathname.includes('/diffgle/')) event('diffgle_click');
    }
    if (e.target.closest('[data-run]')?.textContent.trim()==='Run gradient descent') event('fit_start');
    if (e.target.closest('[data-fit]')) event('fit_step');
  },true);
  const validation=document.getElementById('validation');
  if (validation) new IntersectionObserver(([entry], observer)=>{
    if (entry.isIntersecting && !window[disabled]) {event('validation_view');observer.disconnect();}
  }).observe(validation);
  document.addEventListener('play',e=>{
    if(e.target.matches('video[controls]') && !e.target.loop) event('demo_play');
  },true);
})();
