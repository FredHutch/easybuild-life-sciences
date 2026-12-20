(function(){
  var q=document.getElementById('sw-q'), cards=[].slice.call(document.querySelectorAll('.sw-card')),
      chips=[].slice.call(document.querySelectorAll('.sw-chip')), count=document.getElementById('sw-count');
  var params=new URLSearchParams(location.search);
  if(params.get('q')) q.value=params.get('q');
  var want=(params.get('arch')||'').toLowerCase().split(',').filter(Boolean);
  chips.forEach(function(c){ if(want.indexOf(c.dataset.arch)>=0) c.setAttribute('aria-pressed','true');
    c.addEventListener('click',function(){
      c.setAttribute('aria-pressed', c.getAttribute('aria-pressed')==='true'?'false':'true'); apply(); });});
  q.addEventListener('input',apply);
  function apply(){
    var text=q.value.trim().toLowerCase(),
        on=chips.filter(function(c){return c.getAttribute('aria-pressed')==='true';})
                .map(function(c){return c.dataset.arch;}), n=0;
    cards.forEach(function(card){
      var ok=(!text||card.dataset.search.indexOf(text)>=0) &&
             on.every(function(a){return card.dataset.arch.split(' ').indexOf(a)>=0;});
      card.hidden=!ok; if(ok) n++; });
    count.textContent=n+' of '+cards.length+' packages shown';
  }
  apply();
})();
