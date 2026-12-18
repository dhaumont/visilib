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

#include <filesystem>
#include <string>
#include <vector>

namespace visilibDemo
{
    /** @brief A modal ImGui folder browser, to open a configuration file or to choose the folder one is saved into.

    It goes anywhere: the path bar takes a folder typed, ".." goes up, the folders of the list are entered with a
    double click, and "Test cases" jumps back to the test case folder. In OPEN mode the .json files are listed and one
    is chosen; in SAVE mode they are listed greyed (the names taken), a folder can be created, and the folder is
    chosen. Each browser remembers the last folder it was used in, for the session and in a small state file read at
    the next launch (see statePath).

    The listing and the folder operations are static and need no ImGui (see list, getParent, createFolder). */
    class DemoFileBrowser
    {
    public:
        enum Mode
        {
            OPEN,   /**< choose a .json file */
            SAVE    /**< choose a folder, the file name beside it */
        };

        struct Entry
        {
            std::string name;   /**< the name in its folder */
            bool folder;        /**< a folder, else a .json file */
        };

        /** @brief The subfolders then the .json files of aFolder, each sorted by name, hidden entries (starting
        with '.') left out. False, with the reason in anError, when the folder cannot be read: nothing throws. */
        static bool list(const std::filesystem::path& aFolder, std::vector<Entry>& someEntries, std::string& anError);

        /** @brief The parent of a folder; the root of the filesystem is its own parent. */
        static std::filesystem::path getParent(const std::filesystem::path& aFolder);

        /** @brief A new folder aName in aParent, its path in aCreated. False, with the reason, when the name is empty,
        holds a separator, or is taken, or the folder cannot be made. */
        static bool createFolder(const std::filesystem::path& aParent, const std::string& aName, std::filesystem::path& aCreated, std::string& anError);

        /** @brief The file holding the last folder of each browser (demo/.browser_state.json). */
        static std::string statePath();

        /** @brief A browser remembering its folder under aKey in the state file, starting in aDefaultFolder when it
        has none (or when that folder is gone). */
        DemoFileBrowser(const std::string& aKey, const std::string& aDefaultFolder);

        /** @brief Ask for the popup, in the last folder used. In SAVE mode aFileName fills the name field, editable
        when anEditableName; with aConfirmOverwrite, saving over an existing file asks first. */
        void open(Mode aMode, const std::string& aTitle, const std::string& aFileName = "", bool anEditableName = false, bool aConfirmOverwrite = false);

        /** @brief Draws the popup, each frame. True once a choice is made: in OPEN mode aChosenPath is the file; in
        SAVE mode it is the folder, and getFileName the name (".json" added when it lacks it). */
        bool draw(std::string& aChosenPath);

        const std::string& getFileName() const { return mFileName; }
        std::string getFolder() const { return mFolder.string(); }

    private:
        void enter(const std::filesystem::path& aFolder);
        void remember() const;
        std::string getSaveName() const;

        std::string mKey;
        std::string mDefaultFolder;
        std::filesystem::path mFolder;
        std::vector<Entry> mEntries;
        std::string mError;
        std::string mPathField;
        std::string mFileName;
        std::string mNewFolder;
        std::string mTitle;
        Mode mMode = OPEN;
        bool mEditableName = false;
        bool mConfirmOverwrite = false;
        bool mAskOverwrite = false;   /**< the overwrite question is shown */
        bool mOpenRequested = false;  /**< the popup is opened at the next draw */
        int mSelected = -1;
    };
}
