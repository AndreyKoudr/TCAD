/*
BSD 2-Clause License

Copyright (c) 2020, Andrey Kudryavtsev (andrewkoudr@hotmail.com)
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this
   list of conditions and the following disclaimer.

2. Redistributions in binary form must reproduce the above copyright notice,
   this list of conditions and the following disclaimer in the documentation
   and/or other materials provided with the distribution.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
*/

#include "obackground.h"

/**
  Cell node numeration :
                           7-------18--------6 
                          /|                /|    
                        19 |     25       17 |     
                        /  |              /  |          
                       4--------16-------5   14   
       K               |  15      23     |   |     
                       |   |             | 22|    
       |    J          |24 |    21       |   |
       |              12   3------10----13---2 
       |  /            |  /              |  / 
       | /             | 11      20      | 9
       |/              |/                |/
       *------ I       0--------8--------1
                                          
*/

/** Offsets from the centre. */
const std::array<IPosition,27> cellCentreOffsets = {
  IPosition(-1,-1,-1),
  IPosition(+1,-1,-1),
  IPosition(+1,+1,-1),
  IPosition(-1,+1,-1),
  IPosition(-1,-1,+1),
  IPosition(+1,-1,+1),
  IPosition(+1,+1,+1),
  IPosition(-1,+1,+1),

  IPosition( 0,-1,-1),
  IPosition(+1, 0,-1),
  IPosition( 0,+1,-1),
  IPosition(-1, 0,-1),

  IPosition(-1,-1, 0),
  IPosition(+1,-1, 0),
  IPosition(+1,+1, 0),
  IPosition(-1,+1, 0),

  IPosition( 0,-1,+1),
  IPosition(+1, 0,+1),
  IPosition( 0,+1,+1),
  IPosition(-1, 0,+1),

  IPosition( 0, 0,-1),
  IPosition( 0,-1, 0),
  IPosition(+1, 0, 0),
  IPosition( 0,+1, 0),
  IPosition(-1, 0, 0),
  IPosition( 0, 0,+1),

  IPosition( 0, 0, 0)
};

