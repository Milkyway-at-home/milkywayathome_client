/*
 *  Copyright (c) 2010-2011 Matthew Arsenault
 *  Copyright (c) 2010-2011 Rensselaer Polytechnic Institute
 *
 *  This file is part of Milkway@Home.
 *
 *  Milkway@Home is free software: you may copy, redistribute and/or modify it
 *  under the terms of the GNU General Public License as published by the
 *  Free Software Foundation, either version 3 of the License, or (at your
 *  option) any later version.
 *
 *  This file is distributed in the hope that it will be useful, but
 *  WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 *  General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with this program.  If not, see <http://www.gnu.org/licenses/>.
 */

#include "milkyway_config.h"

#if HAVE_SYS_TIME_H
  #include <sys/time.h>
#endif

#if HAVE_SYS_STAT_H
  #include <sys/stat.h>
#endif

#include "milkyway_util.h"
#include "milkyway_rename.h"
#include "milkyway_boinc_util.h"




#ifdef _WIN32

static int mw_rename_w32(const char* oldf, const char* newf)
{
    /* Use MoveFileExA directly instead of deprecated Windows Transactional NTFS
     * (KtmW32.dll / MoveFileTransactedA), which fails on non-NTFS volumes and
     * can fail intermittently under modern Windows AV/indexer locks. */
    if (MoveFileExA(oldf, newf, MOVEFILE_REPLACE_EXISTING | MOVEFILE_WRITE_THROUGH))
        return 0;
    return (int) GetLastError();
}

#endif /* _WIN32 */


/* Temporary stuff until patch BOINC */
#if BOINC_APPLICATION
static int mw_boinc_rename_aux(const char* oldf, const char* newf)
{
  #ifdef _WIN32
    return mw_rename_w32(oldf, newf);
  #else
    return rename(oldf, newf);
  #endif
}

/* Pretty much boinc_rename() mangled a bit to fit here temporarily */
static int mw_boinc_rename(const char* old, const char* newf)
{
    int retval;
    const double fileRetryInterval = 5;

    retval = mw_boinc_rename_aux(old, newf);
    if (retval)
    {
        double start = mwGetTime();
        do
        {
            mw_boinc_sleep(2.0 * (double) rand() / (double) RAND_MAX);
            retval = mw_boinc_rename_aux(old, newf);
            if (!retval)
                break;
        }
        while (mwGetTime() < start + fileRetryInterval);
    }

    return retval;
}

int mw_rename(const char* oldf, const char* newf)
{
    if (mw_boinc_rename(oldf, newf))
    {
        return rename(oldf, newf);
    }
    return 0;
}

#else /* !BOINC_APPLICATION */

int mw_rename(const char* oldf, const char* newf)
{
  #ifndef _WIN32
    return rename(oldf, newf);
  #else
    if (mw_rename_w32(oldf, newf))
    {
        return rename(oldf, newf);
    }

    return 0;
  #endif /* _WIN32 */
}

#endif /* BOINC_APPLICATION */


