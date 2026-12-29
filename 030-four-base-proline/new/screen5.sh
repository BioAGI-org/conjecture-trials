# screen5.sh run dir diamond db : contigs (600 bases or more) whose best protein match is a labyrinthulomycete
r=$1; d=$2; u=https://s3.amazonaws.com/logan-pub/c/$r/$r.contigs.fa.zst
n=$(curl -sI --max-time 20 $u | tr -d '\r' | awk 'tolower($1)=="content-length:"{print $2}')
[ -z "$n" ] && { echo "$r absent"; exit; }; [ "$n" -gt 2000000000 ] && { echo "$r too-big $n"; exit; }
curl -s --max-time 1500 $u | zstd -dc 2>/dev/null | awk '/^>/{if(length(s)>=600){print h; print s} h=$1; s=""; next} {s=s $0} END{if(length(s)>=600){print h; print s}}' > $d/$r.long.fa
c=$(grep -c '>' $d/$r.long.fa); [ "$c" = 0 ] && { echo "$r contigs 0 lab 0 mito 0"; exit; }
$3 blastx -q $d/$r.long.fa -d $4 -k 1 -e 1e-10 --masking 0 --quiet -p 12 -f 6 qseqid sseqid > $d/$r.hits
echo "$r contigs $c lab $(cut -f2 $d/$r.hits | grep -c '^LAB_') mito $(wc -l < $d/$r.hits)"
