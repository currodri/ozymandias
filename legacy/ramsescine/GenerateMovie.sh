#!/bin/bash

##################################################################################        
# This script automatizes the process of generating movies from .png images.     #        
# It requires as a parameter the beginning of the name of the images to be       #        
# used for the movie. If none is provided, all .png's will be used!              #        
#                                                                                #        
# Author: S.Martin-Alvarez, 04/03/2018                                           #
# Updated: Curro Rodriguez Montero, 11/12/2020                                   #
# Updated: Curro Rodriguez Montero, 26/02/2021                                   #
# Updated: Curro Rodriguez Montero, 28/06/2022                                   #
##################################################################################        
# Obtain flags for frame generator code
VARS=''
LIM='galaxy'
ITYPE='single'
MODEL=''
FOLDER=$(pwd)
FPS=24
print_usage() {
  printf "Usage: ./GenerateMovie.sh -v [VARS] -m [MODEL] -l [LIM] -t [ITYPE] -s [FPS] -f [FOLDER]"
}

while getopts 'l:t:f:v:m:s:' flag; do
  case "${flag}" in
    v) VARS+=("$OPTARG");;
    m) MODEL+=("$OPTARG");;
    l) LIM="${OPTARG}" ;;
    t) ITYPE="${OPTARG}" ;;
    s) FPS=${OPTARG} ;;
    f) FOLDER="${OPTARG}" ;;
    *) print_usage
       echo
       exit 1 ;;
  esac
done
shift $((OPTIND -1))
# shift "$(($OPTIND -1))"
if [[ "$ITYPE" == "basic" ]]; then
  echo "RGB movie"
elif [[ "$ITYPE" == "grid" ]]; then
  echo "Multi variable movie"
elif [[ "$ITYPE" == "compare" ]]; then
  echo "Model comparison movie"
  if [[ "${MODEL[@]}" == "" ]]; then
    echo "You need to provide a list of models!"
    exit 1
  fi
else
  echo "Single variable movie"
fi
echo "###########################################################################"
echo
echo "                               Movie generator"
echo "                                                                      v1.1 "
echo "###########################################################################"
echo
# Generating pngs from maps
if [ -z $MYPYTHON ]; then
  PYTHON=$(which python)
  echo "Using current Python"
else
  PYTHON=$MYPYTHON
  echo "Python path provided"
fi
echo ${VARS[@]}
echo ${MODEL[@]}
echo "Creating .pngs from map files..."
$PYTHON /mnt/zfsusers/currodri/Codes/ramsescine/GenerateFrames.py ${VARS[@]} --folder $FOLDER --itype $ITYPE --lim $LIM --model ${MODEL[@]}

# Copy all existent images to ordered files to be used in the movie                       
echo "Preparing temporary files: *.png please wait..."
if [[ "$ITYPE" == "compare" ]]; then
  mkdir $(pwd)/temp_$FOLDER
  cd $(pwd)/temp_$FOLDER
elif [[ "$ITYPE" == "grid" ]]; then
  cd $(pwd)/$FOLDER
fi
a=1
for i in *.png; do 
  new=$(printf "%05d.png" "$a")
  cp -i -- "$i" "MovieP$new" 
  a=$((a+1))
done

# Generate movie with ffmpeg and default used parameters                                  
echo "Now generating movie..."
ffmpeg -y -r $FPS -i MovieP%05d.png -c:v libx264 -pix_fmt yuv420p -b 5000k .mp4
#ffmpeg -y -r $FPS -an -i MovieP%05d.png -vb 50M .mp4

# Remove all auxiliary generated movie files                                              
echo "Now cleaning up..."
rm -f MovieP*.png
rm -f comb_*.png
echo $FOLDER
mv .mp4 ../$FOLDER.mp4
if [[ "$ITYPE" == "compare" ]]; then
  cd ../
  rm -r temp_$FOLDER
fi

echo "Done!"
echo "###########################################################################"
echo
