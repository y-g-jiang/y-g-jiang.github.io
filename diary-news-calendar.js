(function () {
    const root = document.getElementById('news-diary-calendar');
    if (!root) return;

    const calendar = window.newsCalendarSnapshot;
    const activityLabels = { Article: '文章', Project: '项目', Video: '视频', GitHub: 'GitHub' };
    const WINDOW_RADIUS = 10;
    const LOAD_STEP = 12;
    const PREVIEW_LENGTH = 84;

    const pad = n => String(n).padStart(2, '0');
    const toIso = d => `${d.getFullYear()}-${pad(d.getMonth() + 1)}-${pad(d.getDate())}`;
    const formatIso = iso => {
        const [y, m, d] = iso.split('-').map(Number);
        return `${y}.${m}.${d}`;
    };
    const formatRange = (start, end) => {
        if (!end || end <= start) return formatIso(start);
        const [sy, sm, sd] = start.split('-').map(Number);
        const [ey, em, ed] = end.split('-').map(Number);
        if (sy === ey && sm === em) return `${sy}.${sm}.${sd}-${ed}`;
        if (sy === ey) return `${sy}.${sm}.${sd}-${em}.${ed}`;
        return `${formatIso(start)}-${formatIso(end)}`;
    };
    const shortMonth = iso => {
        const [y, m] = iso.split('-').map(Number);
        return `${String(y).slice(-2)}.${m}`;
    };

    const diaryEntries = window.diaryNewsEntries
        .filter(e => e && e.date && (e.type === 'day' || e.type === 'month') && String(e.text || '').trim().length > 0)
        .map(e => {
            const id = e.id || `${e.date}:${e.type}`;
            const endDate = e.endDate && e.endDate > e.date ? e.endDate : undefined;
            const body = String(e.text).trim();
            const flat = body.replace(/\s+/g, ' ');
            const preview = flat.length > PREVIEW_LENGTH ? `${flat.slice(0, PREVIEW_LENGTH)}...` : flat;
            return {
                id,
                date: e.date,
                endDate,
                type: e.type,
                kind: 'Diary',
                displayDate: e.type === 'month' ? e.date.slice(0, 7).replace('-', '.') : formatRange(e.date, endDate),
                kindLabel: e.type === 'month' ? '月记' : '日记',
                preview,
                body,
                href: `./diary/datajiang.html#${encodeURIComponent(id)}`
            };
        });
    const activities = calendar.entries.map(entry => ({
        ...entry,
        kindLabel: activityLabels[entry.kind]
    }));
    const allEntries = [...diaryEntries, ...activities]
        .sort((a, b) => b.date.localeCompare(a.date) || a.id.localeCompare(b.id));

    function getCoverageDates(entry) {
        if (!entry.endDate || entry.endDate <= entry.date) return [entry.date];
        const dates = [];
        const cur = new Date(`${entry.date}T00:00:00`);
        const end = new Date(`${entry.endDate}T00:00:00`);
        while (cur <= end) {
            dates.push(toIso(cur));
            cur.setDate(cur.getDate() + 1);
        }
        return dates;
    }

    function computeState(monthOnly) {
        const entries = monthOnly ? diaryEntries.filter(e => e.type === 'month') : allEntries;
        const byDate = new Map();
        const byActivityDate = new Map();
        const activityToEntryDate = new Map();

        for (const entry of entries) {
            const list = byDate.get(entry.date) || [];
            list.push(entry);
            byDate.set(entry.date, list);

            for (const d of getCoverageDates(entry)) {
                const alist = byActivityDate.get(d) || [];
                alist.push(entry);
                byActivityDate.set(d, alist);
                if (!activityToEntryDate.has(d)) {
                    activityToEntryDate.set(d, entry.date);
                }
            }
        }

        const activeDates = Array.from(byDate.keys()).sort((a, b) => b.localeCompare(a));
        const years = Array.from(new Set(Array.from(byActivityDate.keys(), date => Number(date.slice(0, 4)))))
            .sort((a, b) => b - a);
        const totalDays = byActivityDate.size;
        const diaryCount = monthOnly ? entries.length : diaryEntries.length;
        const rangeLabel = years.length
            ? (years[0] === years[years.length - 1] ? String(years[0]) : `${years[years.length - 1]}-${years[0]}`)
            : '';

        return { entries, byDate, byActivityDate, activityToEntryDate, activeDates, years, totalDays, diaryCount, rangeLabel };
    }

    function buildYearGrid(year, byActivityDate) {
        const start = new Date(year, 0, 1);
        const end = new Date(year, 11, 31);
        const days = [];
        const firstDow = start.getDay();
        for (let i = 0; i < firstDow; i++) {
            days.push({ isPadding: true, date: `pad-s-${i}`, level: 0, count: 0 });
        }
        const cur = new Date(start);
        while (cur <= end) {
            const iso = toIso(cur);
            const entries = byActivityDate.get(iso) || [];
            const github = entries.some(entry => entry.kind === 'GitHub');
            const video = entries.some(entry => entry.kind === 'Video');
            const base = entries.filter(entry => entry.kind !== 'GitHub' && entry.kind !== 'Video').length;
            const level = Math.min(base, 4) + Number(github) + Number(video);
            days.push({ isPadding: false, date: iso, count: entries.length, level, github, video });
            cur.setDate(cur.getDate() + 1);
        }
        const trailing = (7 - (days.length % 7)) % 7;
        for (let i = 0; i < trailing; i++) {
            days.push({ isPadding: true, date: `pad-e-${i}`, level: 0, count: 0 });
        }
        const weeks = [];
        for (let i = 0; i < days.length; i += 7) {
            weeks.push(days.slice(i, i + 7));
        }
        const monthMarkers = [];
        let prevLabel = '';
        weeks.forEach((week, wi) => {
            const firstReal = week.find(d => !d.isPadding);
            if (!firstReal) return;
            const label = shortMonth(firstReal.date);
            if (label !== prevLabel) {
                monthMarkers.push({ label, weekIndex: wi });
                prevLabel = label;
            }
        });
        return { weeks, monthMarkers };
    }

    let monthOnly = false;
    let state = computeState(monthOnly);
    let selectedYear = state.years[0] || 2026;
    let selectedDate = state.activeDates[0] || null;
    let visibleStart = 0;
    let visibleEnd = Math.min(Math.max(0, state.activeDates.length - 1), WINDOW_RADIUS * 2);
    let ignoreScrollSync = false;

    const modalBackdrop = document.createElement('div');
    modalBackdrop.className = 'diary-modal-backdrop';
    modalBackdrop.hidden = true;
    modalBackdrop.innerHTML = `
        <div class="diary-modal" role="dialog" aria-modal="true" aria-labelledby="diary-modal-title">
            <div class="diary-modal-head">
                <div>
                    <span class="diary-modal-kind"></span>
                    <strong id="diary-modal-title"></strong>
                </div>
                <div class="diary-modal-actions">
                    <a class="diary-modal-timeline-link" target="_blank" rel="noopener noreferrer">[时间轴]</a>
                    <button type="button" class="diary-modal-close" aria-label="关闭">[关闭]</button>
                </div>
            </div>
            <div class="diary-modal-body"></div>
        </div>
    `;
    document.body.appendChild(modalBackdrop);

    function openModal(entry) {
        modalBackdrop.querySelector('.diary-modal-kind').textContent = `[${entry.kindLabel}] `;
        modalBackdrop.querySelector('#diary-modal-title').textContent = entry.displayDate;
        const link = modalBackdrop.querySelector('.diary-modal-timeline-link');
        link.href = entry.href;
        const body = modalBackdrop.querySelector('.diary-modal-body');
        body.textContent = entry.body;
        modalBackdrop.hidden = false;
        body.scrollTop = 0;
        document.body.style.overflow = 'hidden';
    }

    function closeModal() {
        modalBackdrop.hidden = true;
        document.body.style.overflow = '';
    }

    modalBackdrop.addEventListener('click', e => {
        if (e.target === modalBackdrop) closeModal();
    });
    modalBackdrop.querySelector('.diary-modal-close').addEventListener('click', closeModal);
    window.addEventListener('keydown', e => {
        if (e.key === 'Escape' && !modalBackdrop.hidden) closeModal();
    });

    function selectDate(date, shouldScrollFeed = true) {
        selectedDate = date;
        const y = Number(date.slice(0, 4));
        if (state.years.includes(y) && y !== selectedYear) {
            selectedYear = y;
        }
        const entryDate = state.byDate.has(date) ? date : state.activityToEntryDate.get(date);
        const idx = state.activeDates.indexOf(entryDate);
        if (idx >= 0 && (idx < visibleStart || idx > visibleEnd)) {
            visibleStart = Math.max(0, idx - WINDOW_RADIUS);
            visibleEnd = Math.min(state.activeDates.length - 1, idx + WINDOW_RADIUS);
        }
        render(shouldScrollFeed);
    }

    function selectYear(year) {
        selectedYear = year;
        const yearDates = state.activeDates.filter(d => Number(d.slice(0, 4)) === year);
        const target = yearDates[0] || state.activeDates[0] || null;
        selectedDate = target;
        if (target) {
            const idx = state.activeDates.indexOf(target);
            if (idx >= 0) {
                visibleStart = Math.max(0, idx - WINDOW_RADIUS);
                visibleEnd = Math.min(state.activeDates.length - 1, idx + WINDOW_RADIUS * 2);
            }
        }
        render(true);
    }

    function render(scrollFocusedInsideFeed = false, preserveAnchor = null) {
        const grid = buildYearGrid(selectedYear, state.byActivityDate);
        const visibleDates = state.activeDates.slice(visibleStart, visibleEnd + 1);
        if (selectedDate && !state.byDate.has(selectedDate)) {
            visibleDates.push(selectedDate);
            visibleDates.sort((a, b) => b.localeCompare(a));
        }

        const savedBoardOffset = root.querySelector('.diary-cal-board')?.scrollLeft;
        root.replaceChildren();

        const panel = document.createElement('div');
        panel.className = 'diary-panel';

        const header = document.createElement('div');
        header.className = 'diary-panel-header';
        header.innerHTML = `
            <span><b>${state.entries.length}</b> 条活动</span>
            <span class="diary-panel-meta">${state.diaryCount} 篇日记 · ${state.totalDays} 天记录 · ${state.rangeLabel}</span>
        `;
        panel.appendChild(header);

        if (!monthOnly) {
            const legend = document.createElement('p');
            legend.className = 'diary-cal-legend';
            legend.textContent = calendar.legend;
            panel.appendChild(legend);
        }

        const calShell = document.createElement('div');
        calShell.className = 'diary-cal-shell';

        const board = document.createElement('div');
        board.className = 'diary-cal-board';

        const gridWrap = document.createElement('div');
        gridWrap.className = 'diary-cal-grid';
        gridWrap.style.setProperty('--week-count', String(grid.weeks.length));

        const monthRow = document.createElement('div');
        monthRow.className = 'diary-month-row';
        monthRow.setAttribute('aria-hidden', 'true');
        for (const m of grid.monthMarkers) {
            const span = document.createElement('span');
            span.style.gridColumnStart = String(m.weekIndex + 1);
            span.textContent = m.label;
            monthRow.appendChild(span);
        }
        gridWrap.appendChild(monthRow);

        const bodyRow = document.createElement('div');
        bodyRow.className = 'diary-body-row';

        const weekdays = document.createElement('div');
        weekdays.className = 'diary-weekday-labels';
        weekdays.setAttribute('aria-hidden', 'true');
        weekdays.innerHTML = '<span>Mon</span><span>Wed</span><span>Fri</span>';
        bodyRow.appendChild(weekdays);

        const weeksEl = document.createElement('div');
        weeksEl.className = 'diary-weeks';
        for (const week of grid.weeks) {
            const weekEl = document.createElement('div');
            weekEl.className = 'diary-week';
            for (const day of week) {
                const btn = document.createElement('button');
                btn.type = 'button';
                const isActive = day.count > 0;
                const isSelected = isActive && selectedDate === day.date;
                btn.className = `diary-day${day.isPadding ? ' is-padding' : ''}${isActive ? ' is-clickable' : ''}${isSelected ? ' is-selected' : ''}`;
                btn.style.backgroundColor = day.isPadding ? 'transparent' : calendar.colors[day.level];
                btn.disabled = !isActive;
                if (!day.isPadding) {
                    btn.dataset.date = day.date;
                    btn.dataset.level = day.level;
                    btn.dataset.github = day.github;
                    btn.dataset.video = day.video;
                    btn.title = `${formatIso(day.date)}：${day.count ? `${day.count} 条活动` : '无活动'}`
                        + (day.github ? ' · GitHub +1 档' : '')
                        + (day.video ? ' · 视频 +1 档' : '');
                    btn.setAttribute('aria-label', btn.title);
                }
                if (isActive) {
                    btn.setAttribute('aria-pressed', String(isSelected));
                    btn.addEventListener('click', () => selectDate(day.date));
                }
                weekEl.appendChild(btn);
            }
            weeksEl.appendChild(weekEl);
        }
        bodyRow.appendChild(weeksEl);
        gridWrap.appendChild(bodyRow);
        board.appendChild(gridWrap);
        calShell.appendChild(board);

        const rail = document.createElement('div');
        rail.className = 'diary-year-rail';
        rail.setAttribute('role', 'group');
        rail.setAttribute('aria-label', '活动日历筛选');

        const toggleLabel = document.createElement('label');
        toggleLabel.className = 'diary-month-toggle';
        const checkbox = document.createElement('input');
        checkbox.type = 'checkbox';
        checkbox.checked = monthOnly;
        checkbox.addEventListener('change', () => {
            monthOnly = checkbox.checked;
            state = computeState(monthOnly);
            if (!state.years.includes(selectedYear)) {
                selectedYear = state.years[0] || 2026;
            }
            const yearDates = state.activeDates.filter(d => Number(d.slice(0, 4)) === selectedYear);
            selectedDate = yearDates[0] || state.activeDates[0] || null;
            const idx = selectedDate ? state.activeDates.indexOf(selectedDate) : 0;
            visibleStart = Math.max(0, idx - WINDOW_RADIUS);
            visibleEnd = Math.min(Math.max(0, state.activeDates.length - 1), idx + WINDOW_RADIUS * 2);
            render(true);
        });
        const toggleText = document.createElement('span');
        toggleText.textContent = '仅月记';
        toggleLabel.append(checkbox, toggleText);
        rail.appendChild(toggleLabel);

        for (const y of state.years) {
            const yBtn = document.createElement('button');
            yBtn.type = 'button';
            yBtn.className = `diary-year-btn${y === selectedYear ? ' is-active' : ''}`;
            yBtn.textContent = String(y);
            yBtn.setAttribute('aria-pressed', String(y === selectedYear));
            yBtn.addEventListener('click', () => selectYear(y));
            rail.appendChild(yBtn);
        }
        panel.appendChild(calShell);
        root.append(rail, panel);

        board.scrollLeft = savedBoardOffset ?? 0;
        const selectedCell = board.querySelector('.diary-day.is-selected');
        if (selectedCell && (savedBoardOffset === undefined || scrollFocusedInsideFeed)) {
            const cellRect = selectedCell.getBoundingClientRect();
            const boardRect = board.getBoundingClientRect();
            if (cellRect.left < boardRect.left) {
                board.scrollLeft += cellRect.left - boardRect.left;
            } else if (cellRect.right > boardRect.right) {
                board.scrollLeft += cellRect.right - boardRect.right;
            }
        }

        if (visibleDates.length > 0) {
            const feed = document.createElement('div');
            feed.className = 'diary-feed';

            for (const date of visibleDates) {
                const entriesByDate = date === selectedDate ? state.byActivityDate : state.byDate;
                const dayEntries = entriesByDate.get(date) || [];
                const section = document.createElement('div');
                section.className = `diary-feed-day${date === selectedDate ? ' is-focused' : ''}`;
                section.dataset.entryDate = date;

                for (const entry of dayEntries) {
                    const row = document.createElement('div');
                    row.className = 'diary-feed-row';

                    const datePrefix = document.createElement('b');
                    datePrefix.className = 'diary-feed-date';
                    datePrefix.textContent = `[${entry.displayDate}]`;

                    const kindTag = document.createElement('span');
                    kindTag.className = 'diary-feed-kind';
                    if (entry.type) kindTag.classList.add(`is-${entry.type}`);
                    kindTag.textContent = entry.kindLabel;

                    row.append(datePrefix, ' ', kindTag, ' ');
                    if (entry.kind !== 'Diary') {
                        const link = document.createElement('a');
                        link.className = 'diary-feed-activity';
                        link.textContent = entry.title;
                        link.href = entry.href;
                        link.target = '_blank';
                        link.rel = 'noopener noreferrer';
                        row.appendChild(link);
                        section.appendChild(row);
                        continue;
                    }

                    const textSpan = document.createElement('span');
                    textSpan.className = 'diary-feed-text';
                    textSpan.setAttribute('role', 'button');
                    textSpan.tabIndex = 0;
                    textSpan.textContent = entry.preview;
                    textSpan.title = '点击展开全文';
                    textSpan.addEventListener('click', () => {
                        selectedDate = date;
                        openModal(entry);
                    });
                    textSpan.addEventListener('keydown', e => {
                        if (e.key === 'Enter' || e.key === ' ') {
                            e.preventDefault();
                            selectedDate = date;
                            openModal(entry);
                        }
                    });

                    const readLink = document.createElement('button');
                    readLink.type = 'button';
                    readLink.className = 'diary-feed-open';
                    readLink.textContent = '[全文]';
                    readLink.addEventListener('click', () => {
                        selectedDate = date;
                        openModal(entry);
                    });

                    row.append(textSpan, ' ', readLink);
                    section.appendChild(row);
                }
                feed.appendChild(section);
            }

            feed.addEventListener('scroll', () => {
                if (ignoreScrollSync) {
                    ignoreScrollSync = false;
                    return;
                }
                if (feed.scrollTop < 24 && visibleStart > 0) {
                    const topSec = Array.from(feed.querySelectorAll('.diary-feed-day')).find(
                        el => el.getBoundingClientRect().bottom > feed.getBoundingClientRect().top + 1
                    );
                    const anchor = topSec
                        ? { date: topSec.dataset.entryDate, offset: topSec.getBoundingClientRect().top - feed.getBoundingClientRect().top }
                        : null;
                    visibleStart = Math.max(0, visibleStart - LOAD_STEP);
                    render(false, anchor);
                    return;
                }
                if (feed.scrollHeight - feed.clientHeight - feed.scrollTop < 24 && visibleEnd < state.activeDates.length - 1) {
                    const savedTop = feed.scrollTop;
                    visibleEnd = Math.min(state.activeDates.length - 1, visibleEnd + LOAD_STEP);
                    render(false, { scrollTop: savedTop });
                    return;
                }
            });

            panel.appendChild(feed);

            if (preserveAnchor) {
                ignoreScrollSync = true;
                if (typeof preserveAnchor.scrollTop === 'number') {
                    feed.scrollTop = preserveAnchor.scrollTop;
                } else if (preserveAnchor.date) {
                    const target = feed.querySelector(`[data-entry-date="${preserveAnchor.date}"]`);
                    if (target) {
                        const nextOffset = target.getBoundingClientRect().top - feed.getBoundingClientRect().top;
                        feed.scrollTop += nextOffset - preserveAnchor.offset;
                    }
                }
            } else if (scrollFocusedInsideFeed && selectedDate) {
                const target = feed.querySelector(`[data-entry-date="${selectedDate}"]`);
                if (target) {
                    ignoreScrollSync = true;
                    feed.scrollTop = Math.max(0, target.offsetTop - feed.offsetTop - 4);
                }
            }
        }
    }

    render(false);
})();
