// Research list. Add a new entry anywhere; the page sorts by date, newest first.
// date: YYYYMMDD. image: optional thumbnail path. links: label -> URL.
const RESEARCH = [
    {
        date: 20261024,
        title: 'Physics Dogma',
        authors: 'Jinu Jeong',
        venue: 'Open-source software, v0.1, 2026',
        links: {
            Webpage: 'https://physics-dogma.github.io/',
            Code: 'https://github.com/Physics-Dogma/Physics-Dogma',
        },
    },
    {
        date: 20261007,
        title: 'Pix to Force: Physics-Aware Visual Force Sensing',
        authors: 'Jinu Jeong',
        venue: 'Manuscript in preparation, 2026',
        links: {
            Webpage: 'compliant-finger/index.html',
            Code: 'https://github.com/jinu-jeong/Visual_force_sensing',
            Simulator: 'https://github.com/jinu-jeong/Robotics_simulator',
        },
    },
    {
        date: 20260930,
        title: 'DiffGLE: Differentiable Coarse-Grained Dynamics using Generalized Langevin Equation',
        authors: 'Jinu Jeong, Ishan Nadkarni',
        venue: 'Europhysics Letters 156, 47001 (2026)',
        links: {
            Webpage: 'diffgle/index.html',
            Paper: 'https://doi.org/10.1209/0295-5075/ae9c6e',
            Code: 'https://github.com/jinu-jeong/Differentiable_GLE/tree/v2',
        },
    },
    {
        date: 20220101,
        title: 'Extended DeepILST for Various Thermodynamic States and Applications in Coarse-Graining',
        authors: 'J. Jeong, et al.',
        venue: 'Journal of Physical Chemistry A, 2022',
        links: { Paper: 'https://doi.org/10.1021/acs.jpca.1c10865' },
    },
    {
        date: 20180101,
        title: 'A rapid framework of finite element procedures for the Brownian dynamics of proteins',
        authors: 'J. Jeong',
        venue: 'M.S. Thesis, Seoul National University, 2018',
        links: { Paper: 'https://s-space.snu.ac.kr/handle/10371/160999' },
    },
];

// Font Awesome icon per link label (anything else gets a plain link icon)
const LINK_ICONS = {
    Webpage: 'fas fa-globe',
    Paper: 'fas fa-file-pdf',
    arXiv: 'fas fa-file-lines',
    Code: 'fab fa-github',
    Simulator: 'fas fa-robot',
};

function renderResearch() {
    const html = [...RESEARCH]
        .sort((a, b) => b.date - a.date)
        .map(r => `
            <article class="paper">
                ${r.image ? `<img src="${r.image}" alt="" class="thumb">` : ''}
                <h3>${r.title}</h3>
                <p class="meta">${r.authors}</p>
                <p class="meta">${r.venue}</p>
                <p class="meta">${Object.entries(r.links)
                    .map(([label, url]) => `<a href="${url}" target="_blank"><i class="${LINK_ICONS[label] || 'fas fa-link'}"></i> ${label}</a>`)
                    .join('&ensp;')}</p>
            </article>`)
        .join('');
    document.getElementById('tab-research').innerHTML = html;
}

// Tabs follow the URL hash, so #research can be linked directly
function showTab() {
    const name = location.hash === '#research' ? 'research' : 'about';
    document.querySelectorAll('.tab').forEach(t => { t.hidden = t.id !== `tab-${name}`; });
    document.querySelectorAll('.menu-item').forEach(a => {
        a.classList.toggle('active', a.dataset.tab === name);
    });
    window.scrollTo(0, 0);
}

renderResearch();
window.addEventListener('hashchange', showTab);
showTab();
