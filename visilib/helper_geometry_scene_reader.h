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

#include <charconv>
#include <cstring>
#include <vector>
#include <fstream>
#include <iostream>
#include <string>
#include <string_view>
#include <cstdlib>
#include <iomanip>
#include <limits>

#include "helper_triangle_mesh_container.h"
#include "helper_triangle_mesh.h"
#include "helper_synthetic_mesh_builder.h"

namespace visilib
{
    class HelperTriangleMeshContainer;

    /** @brief An helper class allowing to read triangle mesh stored in the ".obj" file format

    The obj reader code is inspired from Meshlab implementation http://meshlab.sourceforge.net/
    */

    class HelperGeometrySceneReader
    {
    public:

        HelperGeometrySceneReader(HelperTriangleMeshContainer* scene);

        ~HelperGeometrySceneReader();

        bool readFileObj(const std::string& fileName);
        void writeFileObj(const std::string& fileName);
        static void appendMeshToFileObj(std::ofstream& stream, int& anOffset, const std::vector<MathVector3f> & vertices, const std::vector<int> & indices);
        static void appendPolygonToFileObj(std::ofstream& stream, int& anOffset, const std::vector<float> & vertices);
        static void appendSegmentsToFileObj(std::ofstream& stream, int& anOffset, const std::vector<MathVector3f> & vertices, const std::vector<int> & indices);

    private:

        /** @brief The lines of a file, without their end, read by blocks: a line is a view in the block, valid until the next
        call*/
        class LineReader
        {
        public:
            explicit LineReader(std::istream& aStream, size_t aBlockSize = size_t(1) << 20) : mStream(aStream), mBlock(aBlockSize) {}

            /** @brief The next line, false when there is none left*/
            bool getLine(std::string_view& aLine);

        private:
            std::istream& mStream;
            std::vector<char> mBlock;
            size_t mBegin = 0;    /**< @brief The bytes read and not given yet: [mBegin, mEnd) of the block*/
            size_t mEnd = 0;
        };

        /** @brief The words of a line, separated by spaces and tabs, views in the line; none for a comment*/
        static void tokenize(std::string_view aLine, std::vector<std::string_view>& someTokens);

        /** @brief The number at the start of a word, as strtof and atoi read it*/
        static float toFloat(std::string_view aToken);
        static int toInt(std::string_view aToken);

        /** @brief Append the triangles of a polygonal face to an index list, in the winding of the face

        The face is cut in a fan from its first reflex vertex, or from its first vertex if it is convex: exact for
        every convex polygon and every simple quad. A polygon with several reflex vertices is not handled.
        @param aVertices: the coordinates of the vertices, three per vertex
        @param aFace: the vertex indices of the face, at least three
        @param anIndices: the triangle indices, three per triangle
        */
        static void appendFace(const std::vector<float>& aVertices, const std::vector<int>& aFace, std::vector<int>& anIndices);

        HelperTriangleMeshContainer* mScene;
    };

    inline HelperGeometrySceneReader::HelperGeometrySceneReader(HelperTriangleMeshContainer* aScene)
    {
        mScene = aScene;
    }

    inline HelperGeometrySceneReader::~HelperGeometrySceneReader()
    {
    }

    //--------------------------------------------------------------------------------------
    // obj reader code from Meshlab
    //http://meshlab.sourceforge.net/
    //--------------------------------------------------------------------------------------

    inline bool HelperGeometrySceneReader::LineReader::getLine(std::string_view& aLine)
    {
        size_t searched = mBegin;
        while (true)
        {
            const char* const data = mBlock.data();
            const void* const end = searched < mEnd ? std::memchr(data + searched, '\n', mEnd - searched) : nullptr;
            if (end != nullptr)
            {
                const size_t length = static_cast<size_t>(static_cast<const char*>(end) - (data + mBegin));
                aLine = std::string_view(data + mBegin, length);
                mBegin += length + 1;
                return true;
            }
            // the start of a line goes to the front of the block, and the next bytes of the file after it
            const size_t length = mEnd - mBegin;
            if (mBegin > 0)
            {
                std::memmove(mBlock.data(), mBlock.data() + mBegin, length);
            }
            else if (length == mBlock.size())
            {
                mBlock.resize(2 * mBlock.size());   // a line longer than the block
            }
            mBegin = 0;
            mEnd = length;
            searched = length;
            mStream.read(mBlock.data() + mEnd, static_cast<std::streamsize>(mBlock.size() - mEnd));
            const size_t count = static_cast<size_t>(mStream.gcount());
            mEnd += count;
            if (count == 0)
            {
                // the last line, when the file does not end with a line end
                aLine = std::string_view(mBlock.data(), length);
                mBegin = mEnd;
                return length > 0;
            }
        }
    }

    inline void HelperGeometrySceneReader::tokenize(std::string_view aLine, std::vector<std::string_view>& someTokens)
    {
        someTokens.clear();
        if (aLine.empty() || aLine[0] == '#')
        {
            return;
        }
        auto isSpace = [](char c) { return c == ' ' || c == '\t' || c == '\r'; };
        size_t from = 0;
        while (true)
        {
            while (from < aLine.size() && isSpace(aLine[from]))
            {
                from++;
            }
            if (from == aLine.size())
            {
                return;
            }
            size_t to = from + 1;
            while (to < aLine.size() && !isSpace(aLine[to]))
            {
                to++;
            }
            someTokens.push_back(aLine.substr(from, to - from));
            from = to;
        }
    }

    inline float HelperGeometrySceneReader::toFloat(std::string_view aToken)
    {
#ifdef __cpp_lib_to_chars
        // the same float as strtof, in less time; what it does not read whole (a sign +, an overflow) is for strtof
        float value = 0.0f;
        const std::from_chars_result result = std::from_chars(aToken.data(), aToken.data() + aToken.size(), value);
        if (result.ec == std::errc() && result.ptr == aToken.data() + aToken.size())
        {
            return value;
        }
#endif
        return std::strtof(std::string(aToken).c_str(), nullptr);
    }

    inline int HelperGeometrySceneReader::toInt(std::string_view aToken)
    {
        int value = 0;
        const std::from_chars_result result = std::from_chars(aToken.data(), aToken.data() + aToken.size(), value);
        return result.ec == std::errc() ? value : std::atoi(std::string(aToken).c_str());
    }

    inline void HelperGeometrySceneReader::appendFace(const std::vector<float>& aVertices, const std::vector<int>& aFace, std::vector<int>& anIndices)
    {
        const size_t count = aFace.size();
        size_t start = 0;

        bool inRange = true;
        for (int index : aFace)
        {
            inRange = inRange && index >= 0 && static_cast<size_t>(index) < aVertices.size() / 3;
        }

        if (count > 3 && inRange)
        {
            auto vertex = [&](size_t i)
            {
                const size_t offset = 3 * static_cast<size_t>(aFace[i % count]);
                return MathVector3d(aVertices[offset], aVertices[offset + 1], aVertices[offset + 2]);
            };

            // the normal of the whole polygon, valid for a concave one too
            MathVector3d normal = MathVector3d::Zero();
            for (size_t i = 1; i + 1 < count; i++)
            {
                normal += MathVector3d::cross(vertex(i) - vertex(0), vertex(i + 1) - vertex(0));
            }

            // the tolerance keeps the rounding of a straight corner from passing for a reflex one
            const double threshold = -1e-6 * normal.getSquaredNorm();
            for (size_t i = 0; i < count; i++)
            {
                const MathVector3d corner = MathVector3d::cross(vertex(i) - vertex(i + count - 1), vertex(i + 1) - vertex(i));
                if (corner.dot(normal) < threshold)
                {
                    start = i;
                    break;
                }
            }
        }

        for (size_t i = 1; i + 1 < count; i++)
        {
            anIndices.push_back(aFace[start]);
            anIndices.push_back(aFace[(start + i) % count]);
            anIndices.push_back(aFace[(start + i + 1) % count]);
        }
    }

    inline bool HelperGeometrySceneReader::readFileObj(const std::string & fileName)
    {
        std::ifstream stream(fileName.c_str(), std::ios::binary);

        if (!stream.good())
            return false;

        LineReader reader(stream);
        std::string_view line;
        std::vector<std::string_view> tokens;

        std::vector<float> vertices;
        std::vector<int> indices;
        std::vector<int> face;

        size_t faceCount = 0;
        size_t firstVertexIndex = 0;

        /* The vertices and faces read since the last object ("o") make one mesh: the indices of the file are global,
        so the next mesh counts its vertices from the end of this one. */
        auto flushMesh = [&]()
        {
            if (faceCount > 0 && vertices.size() > 0)
            {
                HelperTriangleMesh* mesh = new HelperTriangleMesh(vertices, indices);

                mScene->add(mesh);
            }
            firstVertexIndex += vertices.size() / 3;
            faceCount = 0;
            vertices.clear();
            indices.clear();
        };

        while (reader.getLine(line))
        {
            tokenize(line, tokens);

            int numTokens = static_cast<int>(tokens.size());
            if (numTokens == 0) continue;

            const std::string_view header = tokens[0];

            if (header.compare("g") == 0)	// vertex
            {
                /*std::string surfaceName = "";
                for (int i = 1; i < numTokens; i++)
                {
                surfaceName += tokens[i];
                surfaceName += " ";
                }

                if (faceCount > 0 && vertices.size() > 0)
                {
                GeometryMesh* mesh = new GeometryMesh(vertices, indices);

                mScene->add(mesh);
                firstVertexIndex += (vertices.size()/3);
                }

                faceCount = 0;
                indexCount = 0;

                vertices.clear();
                indices.clear();			*/
            }
            if (header.compare("o") == 0)	// object: a mesh of its own (the groups "g" stay in the one mesh)
            {
                flushMesh();
            }
            else if (header.compare("v") == 0)	// vertex
            {
                if (numTokens < 4) return false;

                // read as a float, not as a double then cast: the shortest decimal of a float reads back as that very float
                float x = toFloat(tokens[1]);
                float y = toFloat(tokens[2]);
                float z = toFloat(tokens[3]);
                vertices.push_back(x);
                vertices.push_back(y);
                vertices.push_back(z);
            }
            else if (header.compare("vt") == 0)	// vertex texture coords
            {
                if (numTokens < 3) return false;

                //float u = static_cast<float>(atof(tokens[1].c_str()));
                //float t = static_cast<float>(atof(tokens[2].c_str()));
            }
            else if (header.compare("vn") == 0)  // vertex normal
            {
                if (numTokens != 4) return false;

                //float nx = (float)atof(tokens[1].c_str());
                //float ny = (float)atof(tokens[2].c_str());
                //float nz = (float)atof(tokens[3].c_str());
            }
            else if ((header.compare("f") == 0))  // face
            {
                size_t vertexCount = tokens.size() - 1;

                if (vertexCount >= 3)
                {
                    faceCount++;

                    // an index starts from 1; a negative one counts back from the last vertex read
                    face.clear();
                    for (size_t i = 0; i < vertexCount; ++i)
                    {
                        const int vertexIndex = toInt(tokens[i + 1]);
                        face.push_back(vertexIndex < 0 ? static_cast<int>(vertices.size() / 3) + vertexIndex
                                                       : vertexIndex - 1 - static_cast<int>(firstVertexIndex));
                    }
                    appendFace(vertices, face, indices);
                }
            }
        }

        flushMesh();

        return true;
    }

    inline void HelperGeometrySceneReader::writeFileObj(const std::string & fileName)
    {
        std::ofstream stream(fileName.c_str());
        auto myMeshArray = mScene->getMeshArray();
        int myOffset = 1;

        for (auto iter = myMeshArray.begin(); iter != myMeshArray.end(); iter++)
        {
            appendMeshToFileObj(stream, myOffset, (*iter)->getVertices(), (*iter)->getIndices());
        }
        stream.close();
    }

    inline void HelperGeometrySceneReader::appendMeshToFileObj(std::ofstream& stream, 
                                                           int& anOffset,
                                                           const std::vector<MathVector3f> & vertices,
                                                           const std::vector<int> & indices
                                                           )
    {   
        // every digit a float needs to read back as itself: an exact alignment survives the file
        stream << std::setprecision(std::numeric_limits<float>::max_digits10);
        stream << "#Mesh (v:" << vertices.size() << ", f:" << indices.size()/3 << ")" << std::endl;
        
        for (size_t i = 0; i < vertices.size(); i++)
        {
            stream << "#v " << anOffset + i << std::endl;
            stream << "v " << vertices[i].x << " " << vertices[i].y << " " << vertices[i].z << std::endl;
        }
   
        size_t i = 0;
    
        while (i < indices.size()/3)
        {                
            stream << "#f " << i + 1 << std::endl;

            stream << "f "  << indices[i*3  ] + anOffset
                    << " "  << indices[i*3+1] + anOffset
                    << " "  << indices[i*3+2] + anOffset << std::endl;
            i++;
        }

        anOffset += vertices.size();             
    }


    inline void HelperGeometrySceneReader::appendPolygonToFileObj(std::ofstream& stream, 
                                                                   int& anOffset,
                                                                   const std::vector<float> & vertices                                                                                                                           
                                                                   )
    {   
        size_t myVertexCount = vertices.size() / 3;
        //Export a Fan for polygon
        stream << "#Polygon (v:" << myVertexCount << ", f:" << myVertexCount - 2 << ")" << std::endl;
    
        for (size_t i = 0; i < myVertexCount; i++)
        {
            stream << "#v " << anOffset + i << std::endl;
            stream << "v " << vertices[i*3] << " " << vertices[i*3+1] << " " << vertices[i*3+2] << std::endl;
        }
        size_t i = 0;
        while (i < myVertexCount -1)
        {  
            stream << "#f " << i << std::endl;
            stream << "f " << anOffset
                    << " "  << anOffset+i
                    << " "  << anOffset+i+1 
                    << std::endl;
            i++;
        }
        anOffset += myVertexCount;  
    }          
    

inline void HelperGeometrySceneReader::appendSegmentsToFileObj(std::ofstream& stream, 
                                                              int& anOffset,
                                                              const std::vector<MathVector3f> & vertices,
                                                              const std::vector<int> & indices                                                                                                                            
                                                                )
    {   
        size_t myLineCount = indices.size() / 2;
        
        if (vertices.size() <  2 || myLineCount < 1)
            return;
        
        stream << "#Lines (v:" << vertices.size() << ", l:" << myLineCount << ")" << std::endl;
        
        for (size_t i = 0; i < vertices.size(); i++)
        {
            stream << "#v " << anOffset + i << std::endl;
            stream << "v " << vertices[i].x << " " << vertices[i].y << " " << vertices[i].z << std::endl;
        }

        size_t i = 0;

        while (i < myLineCount)
        {                
            stream << "#l " << i + 1 << std::endl;

            stream << "l "  << indices[i*2  ] + anOffset
                    << " "  << indices[i*2+1] + anOffset << std::endl;
                    
            i++;
        }

        anOffset += vertices.size(); 
    }
}