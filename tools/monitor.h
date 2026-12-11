/*
  Copyright 2009-2026 Lianqi Wang
  
  This file is part of Multithreaded Adaptive Optics Simulator (MAOS).

  MAOS is free software: you can redistribute it and/or modify it under the
  terms of the GNU General Public License as published by the Free Software
  Foundation, either version 3 of the License, or (at your option) any later
  version.

  MAOS is distributed in the hope that it will be useful, but WITHOUT ANY
  WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR
  A PARTICULAR PURPOSE.  See the GNU General Public License for more details.

  You should have received a copy of the GNU General Public License along with
  MAOS.  If not, see <http://www.gnu.org/licenses/>.
*/
#ifndef AOS_TOOLS_MONITOR_H
#define AOS_TOOLS_MONITOR_H
//#include <glib.h>
//#include <gtk/gtk.h>
//#include <glib/gprintf.h>
#include "../sys/sys.h"
#include "mygtk.h"

#if USE_COLUMN_VIEW
typedef struct _MonJob job_row_t;//a row of the job list (GListStore item)
#else
typedef GtkTreeRowReference job_row_t;//a row of the job list
#endif
/**
   Information for each process.
*/
typedef struct proc_t{
	int hid;/*host id. hosts[hid] gives hostname. */
	int pid;
	double frac;
	int oldinfo;
	//int iseed_old;
	char* path;
	status_t status;
	char time3[80];
	job_row_t* row;
	time_t tlast;//time of last update from host
	//time_t timstart;//job added time
	//time_t timlast;//job last status change time
	struct proc_t* next;
}proc_t;
/*void proc_remove(int id,int pid, int flag); */
gboolean refresh(proc_t* p);
//void kill_job_event(GtkWidget* btn, GdkEventButton* event, proc_t* p);
void notify_user(proc_t* p);

extern GtkWidget* window;
extern GtkWidget* notebook;
extern GtkWidget** pages;
extern GdkPixbuf* icon_main;
extern GdkPixbuf *icon_draw;
extern GdkPixbuf* icon_finished;
extern GdkPixbuf* icon_failed;
extern GdkPixbuf* icon_running;
extern GdkPixbuf* icon_waiting;
extern GdkPixbuf *icon_cancel;
extern GdkPixbuf *icon_save;
extern GdkPixbuf* icon_skip;
extern GdkPixbuf *icon_clear;
extern GdkPixbuf *icon_connect;
//extern GtkWidget* textscroll;
//extern GtkTextBuffer* textbuffer;
gboolean update_title(gpointer data);
GtkWidget* new_page(int ihost);
gboolean remove_entry(job_row_t* row);
GtkWidget* monitor_new_entry_progress(void);
GtkWidget* monitor_new_progress(int vertical, int length);
void* listen_host(void*pmsock);
void add_host_wrap(int ihost);
gboolean host_down(gpointer data);
gboolean host_up(gpointer data);
gboolean update_progress(gpointer input);
gboolean host_added_wrap(gpointer data);
void kill_job(proc_t* p);
int host2i(const char* hostn);
void clear_job_wrap(int ihost, int flag);
void kill_job_wrap(int ihost, int pid);
void save_job_wrap();
void scheduler_cmd_wrap(int ihost, int pid, int command);
extern const char *mailto;
extern int plot_enabled;
extern int headless;
extern gint cur_ihost;
void handle_job_action(int imenu);
#endif
