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
#include <memory>
#include <mutex>
#include <string>
#include <vector>

#include "visibility_split_tree.h"
#include "visibility_event.h"
#include "demo_scene_receivers.h"

namespace visilibDemo
{
    /* What the bake found for one side of one receiver, for one light. */
    enum class DemoBakeStatus : uint8_t
    {
        PENDING,     /* not baked yet (never in the file) */
        TREE,        /* a complete query: its split tree when the shadow is extracted, its arcs when the discontinuities are */
        UNLIT,       /* the light is wholly behind this side of the receiver: no query */
        TIMED_OUT,   /* the query ran out of its budget */
        FAILED,      /* the query failed, or gave no valid tree */
        COUNT
    };

    struct DemoBakeEntry
    {
        DemoBakeStatus status = DemoBakeStatus::PENDING;
        std::shared_ptr<const visilib::VisibilitySplitTree> tree;   /* TREE only, when the shadow is extracted (else null) */
        std::vector<visilib::ShadowDiscontinuityTrace> traces;      /* TREE only: the shadow discontinuities, when they are extracted */
        float seconds = 0.0f;                                       /* the time of the query */
    };

    /* The receivers of a scene and, per light, what the bake found for each side of each: written by the baker thread,
    read by the interface and by the renderer (through a snapshot), under a lock.

    A side of a patch is the side its normal points to (FRONT) or the other one (BACK). Each side has its own query:
    the light reaches a side only from the part of the light in front of it (the query clips the light to the front of
    the receiver), and a light the plane of the patch cuts lights both. A one-sided patch has no BACK to light.

    The bake of the ambient occlusion has no light: the lights of a patch are the tiles of the box around it (see
    DemoSceneBaker::getAmbientTiles), whose number is its own. */
    class DemoBakedScene
    {
    public:
        DemoBakedScene() = default;
        DemoBakedScene(const DemoBakedScene& anOther);
        DemoBakedScene& operator=(const DemoBakedScene& anOther) = delete;

        /* The receivers, for aTriangleCount scene triangles and aLightCount lights, all pending. */
        void setPatches(std::vector<DemoReceiverPatch> somePatches, size_t aTriangleCount, size_t aLightCount);

        /* The same, aLightCounts[p] lights for the patch p. */
        void setPatches(std::vector<DemoReceiverPatch> somePatches, size_t aTriangleCount, const std::vector<size_t>& someLightCounts);

        const std::vector<DemoReceiverPatch>& getPatches() const { return mPatches; }
        /* The patch of each scene triangle (-1 for none: a degenerate triangle), and the ground's: one patch, or its
        tiles when the ground is split (none without a ground). */
        const std::vector<int>& getTrianglePatches() const { return mTrianglePatches; }
        const std::vector<size_t>& getGroundPatches() const { return mGroundPatches; }
        bool isGroundPatch(size_t aPatch) const { return aPatch < mPatches.size() && mPatches[aPatch].ground; }
        /* The largest number of lights of a patch, and that of one. */
        size_t getLightCount() const { return mLightCount; }
        size_t getLightCount(size_t aPatch) const { return aPatch < mPatches.size() ? mFirst[aPatch + 1] - mFirst[aPatch] : 0; }

        /* The ground polygon as the bake of aLight lit it: the receiver of its tree (enlarged when the bake enlarged
        it, see DemoSceneBaker), else the ground patch as given; a split ground: the convex hull of its tiles (enlarged
        before it was split, see DemoSceneBaker::Job::groundSplit); empty without a ground. */
        std::vector<visilib::MathVector3d> getGroundPolygon(size_t aLight) const;

        enum Side
        {
            FRONT,
            BACK,
            SIDE_COUNT
        };

        DemoBakeEntry getEntry(size_t aLight, size_t aPatch, size_t aSide) const;
        void setEntry(size_t aLight, size_t aPatch, size_t aSide, const DemoBakeEntry& anEntry);

        /* The status of an entry, without a copy of it. */
        DemoBakeStatus getEntryStatus(size_t aLight, size_t aPatch, size_t aSide) const;

        /* The status of a side for all its lights: PENDING when one is, else TIMED_OUT or FAILED when one is. */
        DemoBakeStatus getStatus(size_t aPatch, size_t aSide) const;

        /* The shadow discontinuities of every side baked for aLight, appended to someTraces. */
        void getTraces(size_t aLight, std::vector<visilib::ShadowDiscontinuityTrace>& someTraces) const;

        /* Bumped by every setEntry: whoever shows the bake reads it again when it changed. */
        size_t getRevision() const;

        /* The counts of the sides of the patches (two per patch, or their FRONT sides alone with aFrontOnly), for the light
        aLight, or for every light of each with cAllLights. */
        static constexpr size_t cAllLights = size_t(-1);
        struct Counts
        {
            size_t total = 0, trees = 0, unlit = 0, timedOut = 0, failed = 0;
            size_t arcs = 0;        /* the shadow discontinuities of the sides done */
            size_t getDone() const { return trees + unlit + timedOut + failed; }
            double seconds = 0.0;   /* the sum of the query times */
        };
        Counts getCounts(size_t aLight, bool aFrontOnly = false) const;

    private:
        std::vector<DemoReceiverPatch> mPatches;
        std::vector<int> mTrianglePatches;
        std::vector<size_t> mGroundPatches;
        std::vector<size_t> mFirst;                         /* the lights of the patches before each, and one past the last */
        size_t mLightCount = 0;
        /* The index of an entry, or the number of entries when there is none. */
        size_t getIndex(size_t aLight, size_t aPatch, size_t aSide) const;
        std::vector<DemoBakeEntry> mEntries;                /* [2 (first[patch] + light) + side] */
        size_t mRevision = 0;
        mutable std::mutex mMutex;
    };

    /* The bake on disk: one binary file, written as the bake goes, so that it can be stopped and resumed.
    - The header: the magic "VBAK", the version, the hash of what the trees depend on (the scene, the light, the grouping,
      the query settings: see DemoSceneBaker::computeHash), the light count, then the patch table (each patch: its kind,
      ground and one-sided flags, polygon, normal and triangles) and the triangle count.
    - The records, appended: a length prefix, then the patch, the light, the side, the status, the time of the query
      and, for a TREE, a byte of flags (1: a tree, 2: arcs), the tree (VisibilitySplitTree::write) and the arcs (their
      count, then for each its event, containment, receiver normal and polyline). A later record of a side replaces an
      earlier one (a retry). Only the current version is read: a file of another one opens as DAMAGED, to be baked again.
    A crash during a write leaves a truncated last record: the reading stops before it, and open cuts it off. */
    class DemoBakeFile
    {
    public:
        static constexpr uint32_t cVersion = 4;   // 4: VisibilityLightType (the light byte of the trees renumbered)

        enum OpenResult
        {
            CREATED,    /* no file, or a new one asked for: written with the header */
            RESUMED,    /* the file of these settings: its records read */
            STALE,      /* a file of other settings (another hash): left as it is */
            DAMAGED     /* not a bake file, or unreadable: left as it is */
        };

        /* Open the bake of aPath for aHash: read its records into aScene when it is of these settings (its patch table
        must then be the one of aScene), else create it when it is missing or aDiscard. */
        static OpenResult open(const std::string& aPath, uint64_t aHash, DemoBakedScene& aScene, bool aDiscard, std::string& aMessage);

        /* Append the record of a side of a patch and flush it. */
        static bool append(const std::string& aPath, size_t aPatch, size_t aLight, size_t aSide, const DemoBakeEntry& anEntry);

        /* Write the bake of aScene anew, with a record per side done: to a file beside aPath, which then takes its place, so that
        aPath is always a whole bake. */
        static bool rewrite(const std::string& aPath, uint64_t aHash, const DemoBakedScene& aScene);

        /* FNV-1a, 64 bits. */
        static uint64_t hash(const std::string& someBytes);

        /* The same hash of what HelperBinaryStream writes to it, without keeping the bytes. */
        class Hasher
        {
        public:
            void write(const char* someBytes, size_t aCount)
            {
                uint64_t h = mHash;
                for (size_t i = 0; i < aCount; i++)
                {
                    h ^= static_cast<unsigned char>(someBytes[i]);
                    h *= 1099511628211ull;
                }
                mHash = h;
            }

            uint64_t getHash() const { return mHash; }

        private:
            uint64_t mHash = 1469598103934665603ull;
        };

    private:
        /* The result of a TREE record: its tree and its arcs. */
        static bool readResult(std::istream& aRecord, DemoBakeEntry& anEntry);
        static void writeRecord(std::ostream& anOutput, size_t aPatch, size_t aLight, size_t aSide, const DemoBakeEntry& anEntry);
        static void writeHeader(std::ostream& anOutput, uint64_t aHash, const DemoBakedScene& aScene);
        static bool readHeader(std::istream& aStream, uint64_t& aHash, std::vector<DemoReceiverPatch>& somePatches, size_t& aTriangleCount, size_t& aLightCount);
    };
}
