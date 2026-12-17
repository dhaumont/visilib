/*
Visilib, an open source library for exact visibility computation.
Copyright(C) 2021 by Denis Haumont

This file is part of Visilib.

Visilib is free software : you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

Visilib is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with Visilib. If not, see <http://www.gnu.org/licenses/>
*/

#pragma once

#include <cstdint>
#include <string>
#include <vector>

namespace visilibDemo
{
    /* The pictures the demo exports: PNG files written without a library, uncompressed (the deflate stream is made of
    stored blocks), in the pictures folder, named from the time of the export. */
    class DemoImageFile
    {
    public:
        /* Writes an image of 8-bit channels, 3 (RGB) or 4 (RGBA) per pixel, its rows top first. False when the
        arguments do not describe an image or the file cannot be written. */
        static bool writePng(const std::string& aPath, int aWidth, int aHeight, int aChannels, const std::vector<unsigned char>& aPixels);

        /* The CRC-32 of PNG (ISO 3309), over aSize bytes, continued from aCrc (0 to start). */
        static uint32_t computeCrc(const unsigned char* aData, size_t aSize, uint32_t aCrc = 0);

        /* The Adler-32 of zlib, over aSize bytes, continued from anAdler (1 to start). */
        static uint32_t computeAdler(const unsigned char* aData, size_t aSize, uint32_t anAdler = 1);

        /* The folder of the exported pictures: demo/pictures, next to the data folder. */
        static std::string picturesFolder();

        /* The current local time, as the files of one export share it: YYYY-MM-DD_HH-MM-SS. */
        static std::string getTimestamp();

        /* <pictures folder>/<aStamp>_<aSuffix>.png; the folder is created when it does not exist. */
        static std::string getPicturePath(const std::string& aStamp, const std::string& aSuffix);
    };
}
