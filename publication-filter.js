(function () {
    const filter = document.getElementById('publication-filter');
    if (!filter) return;
    const buttons = filter.querySelector('.publication-topics');
    const table = document.getElementById('publications');
    if (!buttons || !table) return;
    const normalize = text => text.replace(/\s+/g, ' ').trim();

    try {
        const data = window.publicationTopics;
        if (!data) {
            throw new Error('Topic data is unavailable');
        }
        const tagsById = new Map(data.items.map(item => [item.id, item.tags]));
        const tagsByTitle = new Map(data.items.map(item => [normalize(item.title), item.tags]));
        const yearGroups = Array.from(table.tBodies);
        for (const group of yearGroups) {
            const yearRow = group.querySelector('.publication-year');
            if (yearRow) {
                yearRow.style.viewTransitionName = `publication-year-${group.dataset.year}`;
            }
        }
        const items = Array.from(table.rows)
            .filter(row => !row.classList.contains('publication-year'))
            .map((row, index) => {
                row.style.viewTransitionName = `publication-${index}`;
                const titleEl = row.querySelector('b');
                const title = titleEl ? normalize(titleEl.textContent) : '';
                const tags = (row.dataset.pubId && tagsById.get(row.dataset.pubId))
                    || tagsByTitle.get(title)
                    || [];
                return {
                    row,
                    year: row.parentElement.dataset.year,
                    tags
                };
            });

        const reducedMotion = window.matchMedia('(prefers-reduced-motion: reduce)');
        let selectedTopic = null;
        let selection = 0;
        let transition = null;
        const totals = new Map([['all', items.length]]);
        for (const item of items) {
            for (const tag of item.tags) {
                totals.set(tag, (totals.get(tag) || 0) + 1);
            }
        }

        function selectTopic(topic, animate = true) {
            if (topic === selectedTopic) {
                return;
            }
            selectedTopic = topic;
            const request = ++selection;
            if (transition) {
                transition.skipTransition();
                transition = null;
            }
            const matching = new Set(items.filter(item => topic === 'all' || item.tags.includes(topic)));
            const update = () => {
                if (request !== selection) {
                    return;
                }
                for (const item of items) {
                    item.row.hidden = !matching.has(item);
                }
                const visibleYears = new Set(Array.from(matching, item => item.year));
                for (const group of yearGroups) {
                    group.hidden = !visibleYears.has(group.dataset.year);
                }
            };
            for (const button of buttons.querySelectorAll('button')) {
                button.setAttribute('aria-pressed', String(button.dataset.topic === topic));
            }

            if (animate && !reducedMotion.matches && typeof document.startViewTransition === 'function') {
                const current = document.startViewTransition(update);
                transition = current;
                current.ready.catch(() => {});
                const clear = () => {
                    if (transition === current) {
                        transition = null;
                    }
                };
                current.finished.then(clear, clear);
            } else {
                update();
            }
        }

        const topicsById = new Map(data.topics.map(topic => [topic.id, topic]));
        const collections = ['highlights'];
        const formats = ['papers', 'web-apps', 'videos', 'articles'];
        const domains = ['imaging-cis', 'audio-recording', 'science-math'];
        const primaryIds = new Set([...collections, ...formats, ...domains]);
        const groups = [
            [{ id: 'all', label: 'All' }, ...collections.map(id => topicsById.get(id)).filter(Boolean)],
            formats.map(id => topicsById.get(id)).filter(Boolean),
            domains.map(id => topicsById.get(id)).filter(Boolean),
            data.topics.filter(topic => !primaryIds.has(topic.id))
        ];

        const icons = {
            all: ['M3 3h7v7H3ZM14 3h7v7h-7ZM3 14h7v7H3ZM14 14h7v7h-7Z'],
            highlights: ['m12 3 2.8 5.7 6.2.9-4.5 4.4 1.1 6.2-5.6-2.9-5.6 2.9 1.1-6.2L3 9.6l6.2-.9Z'],
            papers: ['M14 2H6a2 2 0 0 0-2 2v16a2 2 0 0 0 2 2h12a2 2 0 0 0 2-2V8Z', 'M14 2v6h6', 'M8 13h8', 'M8 17h6'],
            'web-apps': ['M3 5h18v14H3Z', 'M3 9h18', 'm9 14 2 2 4-4'],
            videos: ['M3 3h18v18H3Z', 'm10 8 6 4-6 4Z'],
            articles: ['M12 5C9 3 6 2 2 3v16c4-1 7 0 10 2 3-2 6-3 10-2V3c-4-1-7 0-10 2Z', 'M12 5v16'],
            'imaging-cis': ['M3 3h18v18H3Z', 'm3 17 5-6 4 4 3-3 6 6', 'M16 7h.01'],
            'audio-recording': ['M3 10v4m4-8v12m5-16v20m5-16v12m4-8v4'],
            'science-math': ['M4 19h16', 'M4 15c3-8 6-8 8 0s5 8 8 0'],
            'raw-isp': ['M2 3h7v7H2ZM15 3h7v7h-7ZM2 14h7v7H2ZM15 14h7v7h-7Z', 'M9 6.5h6M9 17.5h6M5.5 10v4M18.5 10v4'],
            'noise-dr': ['M2 12h3c3-16 5-16 7 0s5 16 7 0h3'],
            'color-science': ['M12 2a10 10 0 1 0 10 10c0-2-2-3-4-3h-2a2 2 0 0 1-2-2V5c0-1.7-1-3-2-3Z', 'M7.5 10.5h.01M10.5 7.5h.01M7.5 14.5h.01'],
            'optics-mtf': ['M2 12s4-7 10-7 10 7 10 7-4 7-10 7S2 12 2 12Z', 'M15 12a3 3 0 1 1-6 0 3 3 0 0 1 6 0'],
            'jo-tutorials': ['m12 2 10 5-10 5L2 7Z', 'm2 12 10 5 10-5M2 17l10 5 10-5'],
            'misc-software': ['M12 3H3v18h18v-9', 'm10 11 9-9 3 3-9 9-5 2Z', 'm17 4 3 3']
        };

        const primary = document.createElement('div');
        primary.className = 'publication-topics-primary';
        buttons.appendChild(primary);

        for (const [index, group] of groups.entries()) {
            let container = primary;
            if (index === groups.length - 1) {
                container = document.createElement('div');
                container.className = 'publication-topics-secondary';
                buttons.appendChild(container);
            } else if (index > 0) {
                const separator = document.createElement('span');
                separator.className = 'publication-topic-separator';
                separator.textContent = '\u00b7';
                separator.setAttribute('aria-hidden', 'true');
                primary.appendChild(separator);
            }
            for (const topic of group) {
                const label = topic.label;
                const button = document.createElement('button');
                button.type = 'button';
                const labelText = document.createElement('span');
                labelText.className = 'publication-topic-label';
                labelText.textContent = label;
                button.appendChild(labelText);
                if (icons[topic.id]) {
                    const icon = document.createElementNS('http://www.w3.org/2000/svg', 'svg');
                    icon.setAttribute('class', 'publication-topic-icon');
                    icon.setAttribute('viewBox', '0 0 24 24');
                    icon.setAttribute('fill', 'none');
                    icon.setAttribute('stroke', 'currentColor');
                    icon.setAttribute('stroke-width', '2');
                    icon.setAttribute('stroke-linecap', 'round');
                    icon.setAttribute('stroke-linejoin', 'round');
                    icon.setAttribute('aria-hidden', 'true');
                    icon.setAttribute('focusable', 'false');
                    for (const shape of icons[topic.id]) {
                        const path = document.createElementNS('http://www.w3.org/2000/svg', 'path');
                        path.setAttribute('d', shape);
                        icon.appendChild(path);
                    }
                    button.prepend(icon);
                }
                button.setAttribute('aria-label', label);
                if (topic.id !== 'all') {
                    const total = totals.get(topic.id) || 0;
                    const badge = document.createElement('small');
                    badge.className = 'publication-topic-count';
                    badge.textContent = `(${total})`;
                    button.append(' ', badge);
                    button.setAttribute('aria-label', `${label}, ${total} items`);
                }
                button.dataset.topic = topic.id;
                button.setAttribute('aria-controls', 'publications');
                button.addEventListener('click', () => selectTopic(topic.id));
                container.appendChild(button);
            }
        }

        selectTopic('all', false);
        filter.hidden = false;
    } catch (error) {
        console.warn('Publication topic filters are unavailable.', error);
    }
})();
