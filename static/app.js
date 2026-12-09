const navToggle = document.querySelector('[data-nav-toggle]');
const siteNav = document.querySelector('[data-site-nav]');

if (navToggle && siteNav) {
  navToggle.addEventListener('click', () => {
    const isOpen = navToggle.getAttribute('aria-expanded') === 'true';
    navToggle.setAttribute('aria-expanded', String(!isOpen));
    siteNav.classList.toggle('is-open', !isOpen);
  });
}

const modeSelect = document.querySelector('[data-analysis-mode]');
const queryInput = document.querySelector('[data-query-input]');
const queryLabel = document.querySelector('[data-query-label]');
const examples = document.querySelector('[data-examples]');
const searchForm = document.querySelector('[data-search-form]');

function updateSearchMode() {
  if (!modeSelect || !queryInput || !queryLabel || !examples) return;
  const isHomology = modeSelect.value === 'homology';
  queryLabel.textContent = isHomology ? 'Nucleotide sequence' : 'Gene symbol';
  queryInput.placeholder = isHomology
    ? 'Paste a DNA sequence using A, C, G and T'
    : 'Enter a gene symbol, e.g. PKD1, ABCC6 or CFTR';
  examples.innerHTML = isHomology
    ? '<span>Try an example</span><button type="button" data-example="GAAGGATGGGGTGGCTCCCACTCCTGCTGCTTCTGACTCAATGCT">Example sequence</button>'
    : '<span>Try an example</span><button type="button" data-example="PKD1">PKD1</button><button type="button" data-example="ABCC6">ABCC6</button><button type="button" data-example="CFTR">CFTR</button>';
  window.hphdI18n?.refresh();
}

modeSelect?.addEventListener('change', updateSearchMode);
examples?.addEventListener('click', (event) => {
  const button = event.target.closest('[data-example]');
  if (!button || !queryInput) return;
  queryInput.value = button.dataset.example;
  queryInput.focus();
});

// Gene symbols are one line: Enter runs the search instead of adding a line
// break (Shift+Enter still breaks; sequences may be pasted over several lines).
queryInput?.addEventListener('keydown', (event) => {
  if (event.key !== 'Enter' || event.shiftKey || modeSelect?.value === 'homology') return;
  event.preventDefault();
  searchForm?.requestSubmit();
});

searchForm?.addEventListener('submit', () => {
  if (queryInput) queryInput.value = queryInput.value.trim();
});

searchForm?.addEventListener('reset', () => {
  window.setTimeout(() => {
    updateSearchMode();
    queryInput?.focus();
  }, 0);
});

updateSearchMode();

document.querySelectorAll('[data-dismiss-flash]').forEach((button) => {
  button.addEventListener('click', () => button.closest('.flash')?.remove());
});

document.querySelectorAll('[data-copy]').forEach((button) => {
  button.addEventListener('click', async () => {
    const value = button.dataset.copy || '';
    try {
      await navigator.clipboard.writeText(value);
      const original = button.textContent;
      button.textContent = document.documentElement.lang === 'tr' ? 'Kopyalandı' : 'Copied';
      window.setTimeout(() => { button.textContent = original; }, 1400);
    } catch {
      const helper = document.createElement('textarea');
      helper.value = value;
      helper.style.position = 'fixed';
      helper.style.opacity = '0';
      document.body.appendChild(helper);
      helper.select();
      document.execCommand('copy');
      helper.remove();
    }
  });
});

document.querySelectorAll('[data-card-filter]').forEach((input) => {
  const scope = input.closest('.section') || document;
  const cards = Array.from(scope.querySelectorAll('[data-filter-card]'));
  const empty = scope.querySelector('[data-filter-empty]');
  input.addEventListener('input', () => {
    const query = input.value.trim().toLowerCase();
    let visible = 0;
    cards.forEach((card) => {
      const matches = (card.dataset.searchText || '').toLowerCase().includes(query);
      card.hidden = !matches;
      visible += matches ? 1 : 0;
    });
    if (empty) empty.hidden = visible !== 0;
  });
});

document.querySelectorAll('[data-table-filter]').forEach((input) => {
  const scope = input.closest('.section') || document;
  const rows = Array.from(scope.querySelectorAll('[data-table-row]'));
  const empty = scope.querySelector('[data-table-empty]');
  input.addEventListener('input', () => {
    const query = input.value.trim().toLowerCase();
    let visible = 0;
    rows.forEach((row) => {
      const matches = (row.dataset.searchText || row.textContent).toLowerCase().includes(query);
      row.hidden = !matches;
      visible += matches ? 1 : 0;
    });
    if (empty) empty.hidden = visible !== 0;
  });
});

document.querySelectorAll('[data-sort-table]').forEach((table) => {
  const body = table.querySelector('[data-table-body]');
  if (!body) return;
  table.querySelectorAll('[data-sort]').forEach((button) => {
    button.addEventListener('click', () => {
      const column = Number(button.dataset.sort);
      const numeric = button.dataset.sortType === 'number';
      const direction = button.dataset.direction === 'asc' ? 'desc' : 'asc';
      button.dataset.direction = direction;
      const rows = Array.from(body.querySelectorAll('[data-table-row]'));
      rows.sort((left, right) => {
        const leftCell = left.cells[column];
        const rightCell = right.cells[column];
        const leftValue = leftCell?.dataset.sortValue || leftCell?.textContent.trim() || '';
        const rightValue = rightCell?.dataset.sortValue || rightCell?.textContent.trim() || '';
        let result;
        if (numeric) {
          const leftNumber = Number.parseFloat(leftValue.replace('%', ''));
          const rightNumber = Number.parseFloat(rightValue.replace('%', ''));
          result = (Number.isNaN(leftNumber) ? Infinity : leftNumber) - (Number.isNaN(rightNumber) ? Infinity : rightNumber);
        } else {
          result = leftValue.localeCompare(rightValue, undefined, { numeric: true, sensitivity: 'base' });
        }
        return direction === 'asc' ? result : -result;
      });
      rows.forEach((row) => {
        body.appendChild(row);
        // The alignment panel is a row of this same table, so it has to move
        // with the row it belongs to or sorting would strand it under another hit.
        const panel = body.querySelector(`[data-alignment-panel="${row.dataset.rowId}"]`);
        if (panel) body.appendChild(panel);
      });
    });
  });
});


// Full-width alignment panels on the BLASTN summary table. The pairwise
// report is far wider than the summary columns, so it lives in its own
// colspan row and scrolls inside itself; putting it inside a normal cell
// stretched the table and knocked every column out of alignment.
document.querySelectorAll('[data-alignment-toggle]').forEach((button) => {
  button.addEventListener('click', () => {
    const id = button.dataset.alignmentToggle;
    const panel = document.querySelector(`[data-alignment-panel="${id}"]`);
    if (!panel) return;
    const open = panel.hasAttribute('hidden');
    panel.toggleAttribute('hidden', !open);
    button.setAttribute('aria-expanded', String(open));
    button.classList.toggle('is-open', open);
  });
});

// Grounded literature chatbot. Answers, refusals and API errors all come
// back from /api/chat as structured status values, so the page renders the
// refusal path exactly as deliberately as the success path.
const chatForm = document.getElementById('chat-form');
const chatInput = document.getElementById('chat-input');
const chatThread = document.getElementById('chat-thread');

function chatEscape(value) {
  const holder = document.createElement('div');
  holder.textContent = value;
  return holder.innerHTML;
}

function chatAppend(role, html, modifier) {
  const bubble = document.createElement('div');
  bubble.className = `chat-message chat-message-${role}${modifier ? ' ' + modifier : ''}`;
  bubble.innerHTML = html;
  chatThread.appendChild(bubble);
  bubble.scrollIntoView({ behavior: 'smooth', block: 'end' });
  return bubble;
}

function renderSources(passages, cited) {
  if (!passages || !passages.length) return '';
  const items = passages.map((passage, index) => {
    const number = index + 1;
    const used = cited && cited.includes(number);
    const meta = [passage.journal, passage.year].filter(Boolean).join(' · ');
    return `<li class="chat-source${used ? ' is-cited' : ''}">
      <span class="chat-source-number">[${number}]</span>
      <div>
        <a href="${passage.url}" target="_blank" rel="noopener">${chatEscape(passage.title || passage.pmcid)}</a>
        <small>${chatEscape(meta)}${passage.license ? ' · ' + chatEscape(passage.license) : ''} · ${chatEscape(passage.pmcid)}</small>
        <details><summary>Quoted passage</summary><blockquote>${chatEscape(passage.text)}</blockquote></details>
      </div>
    </li>`;
  });
  // Numbering stays tied to the retrieved order so [n] in the answer always
  // matches; passages the answer never cited are tucked away separately.
  const citedItems = items.filter((_, index) => cited && cited.includes(index + 1));
  const otherItems = items.filter((_, index) => !(cited && cited.includes(index + 1)));
  let html = '';
  if (citedItems.length) {
    html += `<p class="chat-sources-title">Sources cited above</p><ul class="chat-source-list">${citedItems.join('')}</ul>`;
  }
  if (otherItems.length) {
    html += `<details class="chat-uncited"><summary>Also retrieved, not cited (${otherItems.length})</summary><ul class="chat-source-list">${otherItems.join('')}</ul></details>`;
  }
  return `<div class="chat-sources">${html}</div>`;
}

function renderAnswer(text, passages, cited) {
  // Turn [3] into a visible marker; the text itself is escaped first so
  // nothing the model returns can inject markup into the page.
  const body = chatEscape(text)
    .replace(/\[(\d{1,2})\]/g, '<sup class="chat-cite">[$1]</sup>')
    .replace(/\n{2,}/g, '</p><p>')
    .replace(/\n/g, '<br>');
  return `<p>${body}</p>${renderSources(passages, cited)}`;
}

chatForm?.addEventListener('submit', async (event) => {
  event.preventDefault();
  const question = chatInput.value.trim();
  if (!question) return;

  chatAppend('user', `<p>${chatEscape(question)}</p>`);
  chatInput.value = '';
  chatInput.disabled = true;
  const pending = chatAppend('assistant', '<p class="chat-pending">Searching the Ψ Library…</p>');

  try {
    const response = await fetch('/api/chat', {
      method: 'POST',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({ question })
    });
    const data = await response.json();

    if (data.status === 'ok') {
      pending.innerHTML = renderAnswer(data.answer, data.passages, data.cited);
      if (data.fallback) {
        pending.insertAdjacentHTML('beforeend', '<p class="chat-note">Answered by the backup model on this server.</p>');
      }
      if (!data.grounded) {
        pending.insertAdjacentHTML('afterbegin',
          '<p class="chat-warning">This answer cited no passage, so it could not be verified against the Ψ Library. Treat it as unsupported.</p>');
      }
    } else if (data.status === 'out_of_scope') {
      pending.className = 'chat-message chat-message-assistant chat-message-refusal';
      pending.innerHTML = `<p><strong>Outside the Ψ Library.</strong> ${chatEscape(data.message)}</p>
        <p class="chat-note">No model was called for this question.</p>`;
    } else {
      pending.className = 'chat-message chat-message-assistant chat-message-refusal';
      pending.innerHTML = `<p>${chatEscape(data.message || 'Something went wrong.')}</p>`;
    }
  } catch (error) {
    pending.className = 'chat-message chat-message-assistant chat-message-refusal';
    pending.innerHTML = '<p>The request failed. Is the site still running?</p>';
  } finally {
    chatInput.disabled = false;
    chatInput.focus();
    // Re-run the translator so labels inserted just now follow the chosen
    // language; the model's own answer has no entry so it passes through.
    window.hphdI18n?.refresh();
  }
});

chatInput?.addEventListener('keydown', (event) => {
  if (event.key === 'Enter' && !event.shiftKey) {
    event.preventDefault();
    chatForm.requestSubmit();
  }
});

document.querySelectorAll('[data-chat-example]').forEach((button) => {
  button.addEventListener('click', () => {
    chatInput.value = button.dataset.chatExample;
    chatInput.focus();
  });
});

// ---------------------------------------------------------------------------
// Site guide. Deliberately scripted rather than model-driven: instructions
// for using this site are a fixed, knowable set, so answering them from a
// lookup table means the guidance can never drift or invent a feature that
// does not exist. Bilingual, matched on keywords in either language.
// ---------------------------------------------------------------------------
const GUIDE_TOPICS = [
  {
    id: 'primers',
    en: 'Design primers for a gene',
    tr: 'Bir gen için primer tasarla',
    keys: ['primer', 'design', 'tasarla', 'nested', 'long range', 'long-range', 'pcr'],
    stepsEn: [
      'On the home page choose <strong>Get homology</strong> and paste your nucleotide sequence, or choose <strong>Get primers</strong> and enter a gene symbol.',
      'Open the matching FASTA record from the results, then press <strong>BLAST full gene</strong>.',
      'On the BLASTN page press <strong>Primer designer</strong>.',
      'Set only the oligo constraints (length, Tm, GC). The layout is fixed: round 1 is long-range, round 2 is always 500–900 bp.'
    ],
    stepsTr: [
      'Ana sayfada <strong>Get homology</strong> seçip dizinizi yapıştırın veya <strong>Get primers</strong> seçip gen sembolü girin.',
      'Sonuçlardan eşleşen FASTA kaydını açın, ardından <strong>BLAST full gene</strong> düğmesine basın.',
      'BLASTN sayfasında <strong>Primer designer</strong> düğmesine basın.',
      'Yalnızca oligo kısıtlarını ayarlayın (uzunluk, Tm, GC). Düzen sabittir: 1. tur long-range, 2. tur her zaman 500–900 bp.'
    ],
    href: '/#database-search'
  },
  {
    id: 'homology',
    en: 'Find which loci share my sequence',
    tr: 'Dizimi hangi lokuslar paylaşıyor',
    keys: ['homology', 'homoloji', 'fasta', 'sequence', 'dizi', 'search', 'ara', 'match', 'eşleş'],
    stepsEn: [
      'On the home page set <strong>Analysis type</strong> to <strong>Get homology</strong>.',
      'Paste a nucleotide sequence (A, C, G, T, N) up to 5,000 characters.',
      'The search reports the longest exact segment shared with the 14,702 GENCODE loci and every record achieving it.'
    ],
    stepsTr: [
      'Ana sayfada <strong>Analysis type</strong> alanını <strong>Get homology</strong> yapın.',
      'En fazla 5.000 karakterlik bir nükleotid dizisi yapıştırın (A, C, G, T, N).',
      'Arama, 14.702 GENCODE lokusuyla paylaşılan en uzun tam bölümü ve buna ulaşan tüm kayıtları listeler.'
    ],
    href: '/#database-search'
  },
  {
    id: 'specific',
    en: 'See where a locus differs from its paralogs',
    tr: 'Lokus paraloglarından nerede ayrılıyor',
    keys: ['specific', 'özgül', 'spesifik', 'blast', 'alignment', 'hizalama', 'paralog', 'differ', 'fark'],
    stepsEn: [
      'Open a gene record, then press <strong>BLAST full gene</strong>.',
      'The <strong>Gene-specific regions</strong> map at the top bands every stretch dense in discriminating bases.',
      'Press <strong>View</strong> on any hit for the pairwise alignment; differing bases are highlighted, dots mark identities.'
    ],
    stepsTr: [
      'Bir gen kaydını açıp <strong>BLAST full gene</strong> düğmesine basın.',
      'Üstteki <strong>Gene-specific regions</strong> haritası ayırt edici bazlarca yoğun tüm bölgeleri bantlar hâlinde gösterir.',
      'Herhangi bir eşleşmede <strong>View</strong> ile ikili hizalamayı açın; farklı bazlar vurgulanır, noktalar aynı bazları gösterir.'
    ],
    href: '/#database-search'
  },
  {
    id: 'literature',
    en: 'Ask a question about the literature',
    tr: 'Literatüre soru sor',
    keys: ['chat', 'sohbet', 'literature', 'literatür', 'makale', 'article', 'ask', 'sor', 'nvidia', 'psi'],
    stepsEn: [
      'Open <strong>Ask the literature</strong> in the menu.',
      'Ask in Turkish or English — the answer comes back in the language you used.',
      'Every claim is cited; open <strong>Quoted passage</strong> under a source to read the exact sentence it came from.',
      'Questions the Ψ Library cannot support are declined instead of guessed at.'
    ],
    stepsTr: [
      'Menüden <strong>Ask the literature</strong> sayfasını açın.',
      'Türkçe veya İngilizce sorun — cevap sorduğunuz dilde gelir.',
      'Her iddia kaynak gösterilir; bir kaynağın altındaki <strong>Quoted passage</strong> ile geldiği cümleyi okuyabilirsiniz.',
      'Ψ Kitaplığı’nın desteklemediği sorular tahmin edilmez, reddedilir.'
    ],
    href: '/chat'
  },
  {
    id: 'evidence',
    en: 'Look up published primer evidence',
    tr: 'Yayınlanmış primer kanıtını gör',
    keys: ['evidence', 'kanıt', 'published', 'yayın', 'literature primer', 'get primers', 'pubmed', 'omim'],
    stepsEn: [
      'On the home page keep <strong>Get primers</strong> and enter a gene symbol such as PKD1, ABCC6 or CFTR.',
      'Each pair lists its PCR conditions with a direct PubMed link.',
      'The gene context panel summarises why the locus is difficult to genotype.'
    ],
    stepsTr: [
      'Ana sayfada <strong>Get primers</strong> seçili bırakıp PKD1, ABCC6 veya CFTR gibi bir gen sembolü girin.',
      'Her çift, PCR koşullarını doğrudan PubMed bağlantısıyla listeler.',
      'Gen bağlamı paneli, lokusun neden zor genotiplendiğini özetler.'
    ],
    href: '/#database-search'
  },
  {
    id: 'submit',
    en: 'Submit a pseudogene record',
    tr: 'Pseudogen kaydı gönder',
    keys: ['submit', 'gönder', 'submission', 'contribute', 'katkı', 'ekle'],
    stepsEn: ['Open <strong>Submission</strong> in the menu and complete every field; the form validates locally before review.'],
    stepsTr: ['Menüden <strong>Submission</strong> sayfasını açıp tüm alanları doldurun; form incelemeden önce yerel olarak doğrulanır.'],
    href: '/submission'
  }
];

(() => {
  const root = document.querySelector('[data-site-guide]');
  if (!root) return;
  const panel = document.getElementById('site-guide-panel');
  const toggle = root.querySelector('[data-guide-toggle]');
  const closer = root.querySelector('[data-guide-close]');
  const topics = root.querySelector('[data-guide-topics]');
  const body = root.querySelector('[data-guide-body]');
  const input = root.querySelector('[data-guide-input]');

  const isTr = () => document.documentElement.lang === 'tr';

  function renderTopics() {
    topics.innerHTML = GUIDE_TOPICS.map((topic) =>
      `<button type="button" data-guide-topic="${topic.id}">${isTr() ? topic.tr : topic.en}</button>`).join('');
  }

  function renderTopic(topic) {
    const steps = (isTr() ? topic.stepsTr : topic.stepsEn).map((step) => `<li>${step}</li>`).join('');
    const open = isTr() ? 'Sayfayı aç' : 'Open the page';
    body.innerHTML = `<h3>${isTr() ? topic.tr : topic.en}</h3><ol>${steps}</ol>
      <a class="button button-secondary button-full" href="${topic.href}">${open} <span aria-hidden="true">→</span></a>`;
    body.hidden = false;
  }

  function search(value) {
    const needle = value.trim().toLowerCase();
    if (!needle) { body.hidden = true; renderTopics(); return; }
    const scored = GUIDE_TOPICS
      .map((topic) => ({ topic, hits: topic.keys.filter((key) => needle.includes(key)).length }))
      .filter((entry) => entry.hits > 0)
      .sort((a, b) => b.hits - a.hits);
    if (!scored.length) {
      body.innerHTML = `<p class="site-guide-miss">${isTr()
        ? 'Bunu bu sitede yapamıyoruz. Aşağıdaki başlıklardan birini seçin.'
        : 'That is not something this site does. Pick one of the topics below.'}</p>`;
      body.hidden = false;
      return;
    }
    renderTopic(scored[0].topic);
  }

  toggle.addEventListener('click', () => {
    const open = panel.hasAttribute('hidden');
    panel.toggleAttribute('hidden', !open);
    toggle.setAttribute('aria-expanded', String(open));
    root.classList.toggle('is-open', open);
    if (open) { renderTopics(); body.hidden = true; input.value = ''; }
  });
  closer.addEventListener('click', () => toggle.click());
  topics.addEventListener('click', (event) => {
    const button = event.target.closest('[data-guide-topic]');
    if (!button) return;
    const topic = GUIDE_TOPICS.find((entry) => entry.id === button.dataset.guideTopic);
    if (topic) renderTopic(topic);
  });
  input.addEventListener('input', () => search(input.value));
  document.addEventListener('keydown', (event) => {
    if (event.key === 'Escape' && !panel.hasAttribute('hidden')) toggle.click();
  });
  renderTopics();
})();

// Clean addresses: in-page links scroll to their target without adding
// "#section" to the address bar, and an address that arrives with one
// (e.g. from the site guide) is scrolled to and then tidied back to /page.
(() => {
  const scrollToId = (id, smooth) => {
    const target = id && document.getElementById(id);
    if (!target) return false;
    target.scrollIntoView({ behavior: smooth ? 'smooth' : 'auto', block: 'start' });
    return target;
  };
  const tidyAddress = () => {
    if (window.location.hash && window.history && window.history.replaceState) {
      window.history.replaceState(null, '', window.location.pathname + window.location.search);
    }
  };
  document.addEventListener('click', (event) => {
    const link = event.target.closest('a[href^="#"]');
    if (!link || event.defaultPrevented) return;
    const target = scrollToId(decodeURIComponent(link.getAttribute('href').slice(1)), true);
    if (!target) return;
    event.preventDefault();
    if (link.classList.contains('skip-link')) {
      if (!target.hasAttribute('tabindex')) target.setAttribute('tabindex', '-1');
      target.focus({ preventScroll: true });
    }
  });
  const onLoad = () => {
    if (!window.location.hash) return;
    scrollToId(decodeURIComponent(window.location.hash.slice(1)), false);
    tidyAddress();
  };
  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', onLoad, { once: true });
  else onLoad();
})();
