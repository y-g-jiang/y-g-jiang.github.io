'use strict';
const byId = id => document.getElementById(id);
const audio = byId('audio');
const rows = Array.from(document.querySelectorAll('.row'));
const albumPlay = byId('album-play');
const seek = byId('seek');
const session = navigator.mediaSession;
const checkpoint = 'weihao:2026:position';
let index = 0;
let startAt = 0;
let lastSaved = 0;
let pendingPlay = 0;
const timeString = s => Math.floor(s / 60) + ':' + String(Math.floor(s % 60)).padStart(2, '0');
function storePosition() {
  if (!Number.isFinite(audio.currentTime)) return;
  try { localStorage.setItem(checkpoint, JSON.stringify({index, time: startAt || audio.currentTime})); } catch {}
  lastSaved = Date.now();
}
function setPosition() {
  if (!session || !session.setPositionState || !Number.isFinite(audio.duration) || audio.duration <= 0) return;
  try { session.setPositionState({duration: audio.duration, playbackRate: audio.playbackRate, position: Math.min(audio.currentTime, audio.duration)}); } catch {}
}
function showTime() {
  const length = Number.isFinite(audio.duration) ? audio.duration : Number(rows[index].dataset.seconds);
  const pos = Math.min(startAt || audio.currentTime || 0, length);
  seek.max = String(length);
  seek.value = String(pos);
  seek.setAttribute('aria-valuetext', timeString(pos) + ' of ' + timeString(length));
  byId('elapsed').textContent = timeString(pos);
  byId('length').textContent = timeString(length);
}
function showPlayback() {
  const playing = !audio.paused && !audio.ended;
  const action = playing ? 'Pause' : 'Play';
  byId('toggle').setAttribute('aria-label', action);
  byId('glyph').className = playing ? 'pause' : 'tri';
  albumPlay.firstElementChild.className = playing ? 'pause' : 'tri';
  albumPlay.lastElementChild.textContent = playing ? 'Pause' : ((audio.currentTime || startAt || index) && !audio.ended ? 'Resume' : 'Play concert');
  if (session) session.playbackState = playing ? 'playing' : 'paused';
  rows.forEach((row, i) => {
    const active = i === index;
    row.dataset.current = active;
    const pick = row.querySelector('.pick');
    if (active) pick.setAttribute('aria-current','true'); else pick.removeAttribute('aria-current');
    pick.setAttribute('aria-label', (active && playing ? 'Pause ' : 'Play ') + row.querySelector('.work').textContent);
  });
}
function selectTrack(n, offset = 0) {
  if (n < 0 || n >= rows.length) return;
  pendingPlay++;
  index = n;
  startAt = Math.max(0, offset);
  const row = rows[n], title = row.querySelector('.work').textContent;
  const artist = row.querySelector('.artist').textContent, composer = row.querySelector('.composer').textContent;
  audio.src = row.querySelector('.dl').href;
  byId('now-title').textContent = title;
  byId('now-person').textContent = composer + ' · ' + artist;
  byId('prev').disabled = n === 0;
  byId('next').disabled = n === rows.length - 1;
  byId('notice').textContent = '';
  if (session && window.MediaMetadata) {
    session.metadata = new MediaMetadata({title, artist: composer + ' · ' + artist, album: 'Weihao · Autumn Piano Concert',
      artwork: [{src: new URL('weihao.jpg', location.href).href, sizes:'1200x1200', type:'image/jpeg'}]});
  }
  showTime();
  showPlayback();
}
function play() {
  const request = ++pendingPlay;
  if (audio.error) audio.load();
  const result = audio.play();
  if (result) result.catch(err => {
    if (request === pendingPlay && err.name !== 'AbortError') {
      byId('notice').textContent = 'Playback paused. Tap Play to try again.';
      showPlayback();
    }
  });
}
function toggle() { if (audio.paused || audio.ended) play(); else audio.pause(); }
function changeTrack(n) {
  if (n < 0 || n >= rows.length) return;
  selectTrack(n);
  play();
}
function jump(t) {
  const duration = Number.isFinite(audio.duration) ? audio.duration : Number(rows[index].dataset.seconds);
  const pos = Math.min(duration, Math.max(0,t));
  if (audio.readyState) { startAt = 0; audio.currentTime = pos; }
  else { startAt = pos; audio.preload = 'metadata'; audio.load(); }
  showTime();
  setPosition();
  storePosition();
}
rows.forEach((row,n) => row.querySelector('.pick').addEventListener('click',() => n === index ? toggle() : changeTrack(n)));
byId('toggle').addEventListener('click',toggle);
albumPlay.addEventListener('click',() => audio.ended && !audio.loop && index === rows.length-1 ? changeTrack(0) : toggle());
byId('prev').addEventListener('click',() => changeTrack(index-1));
byId('next').addEventListener('click',() => changeTrack(index+1));
const repeatButton = byId('repeat-one');
const repeatKey = 'weihao:2026:repeat-one';
function setRepeatOne(enabled) {
  audio.loop = enabled;
  repeatButton.setAttribute('aria-pressed', String(enabled));
  repeatButton.title = enabled ? 'Turn off repeat one' : 'Repeat this track';
}
try { setRepeatOne(localStorage.getItem(repeatKey) === 'on'); } catch { setRepeatOne(false); }
repeatButton.addEventListener('click', () => {
  setRepeatOne(!audio.loop);
  try { localStorage.setItem(repeatKey, audio.loop ? 'on' : 'off'); } catch {}
});
seek.addEventListener('input',() => jump(Number(seek.value)));
audio.addEventListener('loadedmetadata',() => {
  if (startAt) { audio.currentTime = Math.min(startAt, Math.max(0, audio.duration-0.1)); startAt=0; }
  showTime(); setPosition();
});
audio.addEventListener('timeupdate',() => { showTime(); if (!audio.paused && Date.now()-lastSaved > 4000) storePosition(); });
audio.addEventListener('playing',() => { byId('notice').textContent = ''; showPlayback(); setPosition(); });
audio.addEventListener('pause',() => { showPlayback(); setPosition(); if (!audio.ended) storePosition(); });
audio.addEventListener('seeked',setPosition);
audio.addEventListener('ended',() => {
  if (index+1 < rows.length) changeTrack(index+1);
  else { showPlayback(); try {localStorage.removeItem(checkpoint);} catch {} }
});
audio.addEventListener('error',() => { byId('notice').textContent = 'Could not load this recording. Tap Play to retry.'; });
document.addEventListener('visibilitychange',() => { if(document.hidden && !audio.ended) storePosition(); });
window.addEventListener('pagehide',() => { if(!audio.ended) storePosition(); });
try { if(navigator.audioSession) navigator.audioSession.type = 'playback'; } catch {}
if (session) {
  const actions = {play, pause: () => audio.pause(), previoustrack: () => changeTrack(index-1), nexttrack: () => changeTrack(index+1),
    seekbackward: e => jump(audio.currentTime-(e.seekOffset || 10)), seekforward: e => jump(audio.currentTime+(e.seekOffset || 10)),
    seekto: e => { if(Number.isFinite(e.seekTime)) jump(e.seekTime); }};
  for(const [action,fn] of Object.entries(actions)) { try { session.setActionHandler(action,fn); } catch {} }
}
let saved;
try { saved = JSON.parse(localStorage.getItem(checkpoint)); } catch {}
if (saved && Number.isInteger(saved.index) && rows[saved.index] && Number.isFinite(saved.time)) selectTrack(saved.index,saved.time); else selectTrack(0);

