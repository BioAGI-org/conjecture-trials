# screen.sh run : number of different bait words in all its Logan contigs
u=https://s3.amazonaws.com/logan-pub/c/$1/$1.contigs.fa.zst
n=$(curl -sI --max-time 20 $u | tr -d '\r' | awk 'tolower($1)=="content-length:"{print $2}')
[ -z "$n" ] && { echo "$1 absent"; exit; }; [ "$n" -gt 1000000000 ] && { echo "$1 too-big $n"; exit; }
c=$(curl -s --max-time 900 $u | zstd -dc 2>/dev/null | grep -v '^>' | LC_ALL=C grep -oFf "$(dirname $0)/bait.txt" | sort -u | wc -l); echo "$1 words $c bytes $n"
